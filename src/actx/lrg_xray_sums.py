"""Z145. Local weights at eRASS1 positions beyond the ACT cluster neighbourhoods."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree

from . import lrg_alignment_sums as m
from .compact import signature, write_csv

a, o, c, s, d = m.a, m.o, m.c, m.s, m.d
SAMPLES = ["outside", "inclusive"]
CASES = ["all", "spec", "photo", "one", "radio_clear", "clip3", "high_c"]


def write(name, rows):
    write_csv(o.ROOT / "results" / ("lrg_xray_" + name + ".csv"), pd.DataFrame(rows))


def clusters():
    x, act = s.c.clusters()
    with s.c.catalog.table("xray") as tab:
        np.testing.assert_array_equal(tab["BEST_Z"], x.z)
        kind = np.char.strip(tab["BEST_Z_TYPE"].astype(str))
        spec = np.isin(kind, ["spec_z_boot","cg_spec_z"])
        photo = kind == "photo_z"
        if (spec.sum(), photo.sum(), (kind == "lit_z").sum()) != (3210,8790,247):
            raise ValueError("redshift flags")
        return x, spec, photo, act


def west(x, y):
    use = np.empty(len(x), dtype=bool)
    for start in range(0, len(x), a.BATCH):
        i = slice(start,start+a.BATCH)
        g = SkyCoord(x[i], y[i], unit="deg").galactic
        if np.any(abs(g.b.deg) <= 20.):
            raise ValueError("unexpected mask")
        use[i] = g.l.deg > 180.
    return use


def conditional_weight(keep, label, comp, near):
    """Normalize in the revised sample. Only return coefficients at surviving events."""
    h = label[keep]
    pos = label[near[keep[near]]]
    n = np.bincount(h)
    output = []
    for v in [comp, np.minimum(comp, 3.)]:
        sums = np.bincount(h, weights=v[keep])
        coeff = v[near[keep[near]]]*n[pos]/sums[pos]
        if not np.isfinite(coeff).all():
            raise ValueError("normalization")
        output.append(coeff)
    return output


def summarize(group, ng, h, use, comp, near, shell, dz, field, spec, photo, one, radio):
    ix = use[near]
    w, truncated = conditional_weight(use, h, comp, near)
    flag = [np.ones(len(near),bool), spec, photo, one, radio,
            np.ones(len(near),bool), comp[near] >= 3.]
    terms = [(v[ix], truncated if k=="clip3" else w) for k, v in zip(CASES,flag,strict=True)]
    raw = m.grouped(group[near[ix]], ng, shell[ix], dz[ix], field[ix], terms)
    n = np.bincount(group[use], minlength=ng)
    np.testing.assert_equal(raw[:, :, :, 0, 0, 0].sum(), ix.sum())
    # Direct local normalization on a separately indexed set of retained positions.
    unique, label = np.unique(h[use], return_inverse=True)
    direct = c.normalize(label, comp[use])
    j = np.searchsorted(np.flatnonzero(use), near[ix])
    np.testing.assert_allclose(direct[j], w, atol=1.e-12)
    vals = raw[:, :, :, 0, 1, 1:].sum(axis=(1,2))
    check = m.combine(group[near[ix]], ng, field[ix], direct[j]-1.)
    np.testing.assert_allclose(vals, check, atol=2.e-8, rtol=1.e-10)
    return n, raw, abs(vals-check).max(initial=0.)


def build(tag, selected, cache, cluster, cat, tree, masks, maps, pool):
    ids, ra, dec, info = a.read(tag, selected[0])
    x, spec, photo, act = cluster
    outside = s.distance(ra, dec, act)[0] > 10.
    old = a.fetch(tag)
    levels, group = np.unique(2*s.rs.sky_blocks(ra, dec)+(info["ntile"] >= 3.), return_inverse=True)
    np.testing.assert_equal(levels, old["levels"])
    np.testing.assert_equal(np.bincount(group[outside], minlength=len(levels)),
                            old["values"][:, a.SAMPLES.index("full"), 0, 0])
    covered = west(ra, dec)
    index = np.flatnonzero(covered)
    selected, j, radius, multiple = m.endpoints(ra[index], dec[index], x)
    near = index[selected]
    field, clear, _, reused, err = m.inside_fields(tag, ids, ra, dec, near, cache,
                                                  cat, tree, masks, maps, pool)
    shell, dz = m.classes(radius, info["z"][near], x.z[j])
    cap = np.full(len(ids), a.TAGS.index(tag) % 2)
    h = c.strata(group, cap, info)
    counts, records, audit = [], [], [len(near), reused, err]
    for use in [covered & outside, covered]:
        n, values, deviation = summarize(group,len(levels),h,use,info["weight_comp"],near,
                                         shell,dz,field,spec[j],photo[j],~multiple,clear)
        counts.append(n)
        records.append(values)
        ok = use[near]
        audit.extend([use.sum(),ok.sum(),(ok & (shell==0)).sum(),deviation])
    # Retain cells with a reference or galaxy even if no centre lands near a cluster.
    retain = counts[1] > 0
    return dict(levels=levels[retain], counts=np.stack(counts, axis=1)[retain],
                values=np.stack(records, axis=1)[retain], audit=np.asarray(audit))

def path(tag):
    if tag not in a.TAGS:
        raise ValueError("tag")
    return a.b.BASE / ("lrg_xray_" + tag + ".npz")


def fetch(tag, builder=None):
    if builder is None and not path(tag).exists():
        raise ValueError("run lrg_xray_sums")
    version = signature(Path(__file__), Path(m.__file__), a.version(tag), a.path(tag),
                        Path(s.c.catalog.__file__), m.SHELLS, m.SLICES, CASES, SAMPLES)
    item = a.b.pr.cached(path(tag), version, builder)
    if (item["values"].shape != (len(item["levels"]),2,3,4,len(CASES),2,5) or
            item["counts"].shape != (len(item["levels"]),2) or
            not np.isfinite(item["values"]).all()):
        raise ValueError("invalid cache")
    return item


def merge(items):
    levels = np.unique(np.concatenate([x["levels"] for x in items]))
    out = []
    for key in ["values", "counts"]:
        part = np.zeros((len(levels), 2, 2)+items[0][key].shape[1:])
        for i, item in enumerate(items):
            part[np.searchsorted(levels, item["levels"]), i//2, i%2] += item[key]
        out.append(part)
    return levels, *out


def run(rebuild=False):
    rows = []
    need = [k for k in a.TAGS if rebuild or not path(k).exists()]
    with ExitStack() as stack:
        if need:
            a.b.pr.check_inputs(need+a.b.LAYERS+a.FIELDS)
            selection = a.fresh_selection(need)
            cat = a.p.z.p.raw()
            tree = cKDTree(o.rb.xyz(cat["ra"], cat["dec"]))
            cluster = clusters()
            cache = None
            if any(k in o.OPTICAL for k in need):
                q, _ = d.selected()
                image = d.collect(q)
                cache = q[["id", "ra", "dec"]], image[:, :, 1, 0]-image[:, :, 1, 1]
                del q, image, _
            masks, maps = d.im.images(stack)
            pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for tag in a.TAGS:
            def calculate():
                return build(tag, selection[tag], cache, cluster, cat, tree, masks, maps, pool)
            existed = path(tag).exists()
            item = fetch(tag, calculate)
            if rebuild and existed:
                current = calculate()
                for key in current:
                    np.testing.assert_array_equal(current[key], item[key])
            keys = ["near", "reused", "pixel_error"] + [q+"_"+k for q in SAMPLES
                    for k in ["count", "within10", "within21", "max_error"]]
            rows.append(dict(tag=tag, **dict(zip(keys, item["audit"], strict=True)),
                             size=path(tag).stat().st_size, digest=signature(*item.values())))
            print(tag, item["audit"], flush=True)
    if not rebuild:
        write("audit", rows)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    run(parser.parse_args().rebuild)
