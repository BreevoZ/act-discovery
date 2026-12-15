"""Z144. Contributions by projected separation and cluster redshift."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import lrg_parent_sums as a
from .compact import signature, write_csv

p, c, d, o, s = a.p, a.c, a.d, a.o, a.s
SHELLS = np.array([2.1, 5., 10.])
SLICES = ["compatible", "intermediate", "foreground", "background"]
CASES = ["all", "spec", "no_public_spec", "one", "radio_clear", "clip3", "high_c"]
FIELDS = ["probability"] + a.FIELDS


def write(name, rows):
    write_csv(o.ROOT / "results" / ("lrg_alignment_" + name + ".csv"), pd.DataFrame(rows))


def classes(radius, z, zcl):
    """Foreground means the cluster lies closer than the LRG in redshift."""
    if (not np.isfinite(radius + z + zcl).all() or (zcl <= 0.).any()
            or (radius < 0.).any() or (radius > SHELLS[-1]).any()):
        raise ValueError("cluster coordinates")
    rel = (z-zcl)/(1.+zcl)
    code = np.where(abs(rel) <= .02, 0, np.where(abs(rel) <= .10, 1, np.where(rel > 0., 2, 3)))
    return np.searchsorted(SHELLS, radius), code


def grouped(group, nlevels, shell, dz, fields, variants):
    ids = np.ravel_multi_index((group, shell, dz), (nlevels, len(SHELLS), len(SLICES)))
    length = nlevels*len(SHELLS)*len(SLICES)
    if not np.isfinite(fields).all() or fields.shape != (len(group), 4):
        raise ValueError("map measurements")
    out = np.zeros((length, len(variants), 2, len(FIELDS)))
    for k, (indicator, weight) in enumerate(variants):
        if not np.isfinite(weight).all():
            raise ValueError("weights")
        for j, w in enumerate((indicator.astype(float), indicator*(weight-1.))):
            out[:, k, j, 0] = np.bincount(ids, weights=w, minlength=length)
            for l, v in enumerate(fields.T):
                out[:, k, j, l+1] = np.bincount(ids, weights=w*v, minlength=length)
    return out.reshape(nlevels, len(SHELLS), len(SLICES), len(variants), 2, len(FIELDS))

def cluster_info():
    cl = s.c.clusters()[1]
    with s.c.catalog.table("act") as h:
        np.testing.assert_array_equal(cl.z, h["redshift"])
        spec = h["redshiftType"].astype(str) == "spec"
        src = h["redshiftSource"].astype(str)
        phot = h["redshiftType"].astype(str) == "phot"
        if not (spec ^ phot).all() or spec.sum() != 4133 or phot.sum() != 5907:
            raise ValueError("ACT redshift metadata")
        return cl, spec, src


def endpoints(ra, dec, clusters):
    near = s.c.nearest(s.c.Catalog(ra, dec, np.zeros(len(ra))), clusters)
    inside = np.flatnonzero(near.sep <= 10.)
    j, rad = near.row[inside], near.sep[inside]
    tree = cKDTree(o.rb.xyz(clusters.ra, clusters.dec))
    # All second-nearest positions can only enter the diagnostic mask.
    angular, idx = tree.query(o.rb.xyz(ra[inside], dec[inside]), k=2, workers=3)
    np.testing.assert_array_equal(j, idx[:, 0])
    multiple = angular[:, 1] <= 2.*np.sin(5.*o.geo.ARCMIN)
    pick = np.unique(np.r_[np.linspace(0, len(inside)-1, 36, dtype=int),
                           np.flatnonzero(multiple)[:8]])
    direct = abs(o.geo.vector(ra[inside[pick], None], dec[inside[pick], None],
                              clusters.ra[None], clusters.dec[None]))
    np.testing.assert_array_equal(direct.argmin(axis=1), j[pick])
    np.testing.assert_array_equal((direct <= 10.).sum(axis=1) > 1, multiple[pick])
    return inside, j, rad, multiple


def inside_fields(tag, ids, ra, dec, near, cache, cat, tree, masks, maps, pool):
    if tag in o.OPTICAL:
        old, full, radio, _ = a.observe(tag, ids, ra, dec, cache, cat, tree, masks, maps, pool)
        fields, clear, reused = full[near], radio[near], old[near].sum()
    else:
        x, y = ra[near], dec[near]
        full, reused = None, 0
        fields = np.zeros((len(near), len(a.FIELDS)))
        clear = np.zeros(len(near), dtype=bool)
        for start in range(0, len(x), a.BATCH):
            k = slice(start, start+a.BATCH)
            measured = c.a.a.sample(x[k], y[k], masks, maps, pool)
            fields[k] = measured[:, :, 1, 0]-measured[:, :, 1, 1]
            clear[k] = c.a.radio(x[k], y[k], cat, tree)[0] > 126.
    i = np.unique(np.linspace(0, len(near)-1, 64, dtype=int))
    img = p.audit.w.pixels(ra[near[i]], dec[near[i]], masks, maps)
    err = abs(fields[i]-(img[:, :, 1, 0]-img[:, :, 1, 1])).max()
    if err > 1.e-8:
        raise ArithmeticError("mask or map registration")
    return fields, clear, full, reused, err


def combine(group, ng, field, w):
    return np.stack([np.bincount(group, weights=x*w, minlength=ng) for x in field.T], axis=1)


def build(tag, selection, cache, cluster, cat, tree, masks, maps, pool):
    ids, ra, dec, info = a.read(tag, selection[0])
    n = len(ra)
    cap = a.TAGS.index(tag) % 2
    cl, spec, source = cluster
    near, j, radial, multiple = endpoints(ra, dec, cl)
    shell, dz = classes(radial, info["z"][near], cl.z[j])
    levels, group = np.unique(2*s.rs.sky_blocks(ra, dec)+(info["ntile"] >= 3.), return_inverse=True)
    h = c.strata(group, np.full(n, cap), info)
    comp = info["weight_comp"]
    u = c.normalize(h, comp)
    clipped = c.normalize(h, np.minimum(comp, 3.))[near]
    field, clear, full, reused, pixel_error = inside_fields(
            tag, ids, ra, dec, near, cache, cat, tree, masks, maps, pool)
    cases = [np.ones(len(near), bool), spec[j], spec[j] & (source[j] != "PublicSpec"),
             ~multiple, clear, np.ones(len(near), bool), comp[near] >= 3.]
    weights = [(flag, clipped if name == "clip3" else u[near])
               for flag, name in zip(cases, CASES, strict=True)]
    values = grouped(group[near], len(levels), shell, dz, field, weights)
    # The earlier data measured all locations and the outside population independently.
    old = a.fetch(tag)
    np.testing.assert_array_equal(levels, old["levels"])
    both = old["values"][:, [a.SAMPLES.index(x) for x in ["clusters_kept", "full"]], :2, :5]
    direct = values[:, :, :, 0, 0].sum(axis=(1, 2))
    expected = both[:, 0, 0]-both[:, 1, 0]
    np.testing.assert_allclose(direct, expected, atol=2.e-7, rtol=1.e-10)
    raw = both[:, :, 1]-both[:, :, 0]
    renorm = raw[:, 0]-raw[:, 1]-values[:, :, :, 0, 1].sum(axis=(1, 2))
    literal = np.nan
    if full is not None:
        out = np.ones(n, dtype=bool)
        out[near] = False
        hl = np.unique(h[out], return_inverse=True)[1]
        v = c.normalize(hl, comp[out])
        check = combine(group[out], len(levels), np.column_stack([np.ones(out.sum()), full[out]]),
                        u[out] - v)
        np.testing.assert_allclose(renorm, check, atol=2.e-7, rtol=1.e-10)
        literal = abs(renorm-check).max()
    audit = [n, len(near), reused, pixel_error, multiple.sum(), spec[j].sum(),
             (source[j] == "PublicSpec").sum(), abs(direct-expected).max(), literal]
    return dict(levels=levels, values=values, both=both, audit=np.asarray(audit))

def path(tag):
    if tag not in a.TAGS:
        raise ValueError("tag")
    return a.b.BASE / ("lrg_alignment_" + tag + ".npz")


def fetch(tag, builder=None):
    if builder is None and not path(tag).exists():
        raise ValueError("run lrg_alignment_sums")
    version = signature(Path(__file__), a.version(tag), a.path(tag), Path(s.c.catalog.__file__),
                        SHELLS, SLICES, CASES, FIELDS)
    item = a.b.pr.cached(path(tag), version, builder)
    shape = len(item["levels"]), 3, 4, len(CASES), 2, 5
    if item["values"].shape != shape or not np.isfinite(item["values"]).all():
        raise ValueError("summary layout")
    return item


def merge(items):
    levels = np.unique(np.concatenate([x["levels"] for x in items]))
    out = []
    for key in ["values", "both"]:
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
            cat = p.z.p.raw()
            tree = cKDTree(o.rb.xyz(cat["ra"], cat["dec"]))
            cluster = cluster_info()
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
            keys = ["n", "near", "reused", "pixel_error", "multiple", "spec", "public",
                    "earlier_max_error", "renorm_max_error"]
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
