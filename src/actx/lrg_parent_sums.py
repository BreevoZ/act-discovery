"""Z143. Uniform LRG and survey-random samples, including both end slices."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from . import radio_completeness as prior
from .compact import signature, write_csv

c = prior.c
p, b, d, o, s = c.p, c.b, c.p.d, c.o, c.s
TAGS = list(o.OPTICAL) + list(b.CAPS)
SAMPLES = ["full", "core", "ends", "low", "high", "clusters_kept", "radio_clear", "earlier"]
MODES = ["unit", "local_c", "local_w", "catalogue", "raw_c", "other", "pair12", "high_c"]
FIELDS = list(d.MAPS)
# Per level, sample and weight, save weight sum, four weighted fields, sum of
# squared coefficients and half absolute change (last applies to local modes).
COLS = 1 + len(FIELDS) + 2
BATCH = 180000


def write(name, rows):
    write_csv(o.ROOT / "results" / ("lrg_parent_" + name + ".csv"), pd.DataFrame(rows))


def core(z):
    return (z >= .45) & (z < 1.05)


def load_optical(tag):
    """Use the validated bitset for central randoms, retain a disjoint set to mask."""
    with fits.open(o.raw(tag), memmap=True) as hd:
        t = hd[1].data
        keep = ((t["Z"] > .4) & (t["Z"] < 1.1) & (t["WEIGHT"] > 0.))
        n = int(keep.sum())
        if tag in b.CAPS:
            ready, _ = b.collect(tag)
            if np.any(ready & ~(core(t["Z"]) & keep)):
                raise ValueError("random membership")
            keep &= ~core(t["Z"])
            old = np.flatnonzero(ready)
        else:
            old = np.empty(0, dtype=int)
        i = np.flatnonzero(keep & (t["DEC"] >= -34.5) & (t["DEC"] < 23.))
        x = t["RA"][i].astype(float)
        y = t["DEC"][i].astype(float)
        use = abs(SkyCoord(x, y, unit="deg").galactic.b.deg) > 20.
        return old, pd.DataFrame(dict(i=i[use], ra=x[use], dec=y[use])), n


def fresh_selection(tags):
    inputs = {tag: load_optical(tag) for tag in tags}
    table = pd.concat([q.assign(code=j) for j, (_, q, _) in enumerate(inputs.values())],
                      ignore_index=True).sort_values("dec", kind="stable")
    flow = {k: [n, len(old), len(q)] for k, (old, q, n) in inputs.items()}
    for layer, radius in zip(b.LAYERS, b.RADIUS, strict=True):
        h, prefix = o.vd.grid(layer)
        x, y = table.ra.values, table.dec.values
        accept = o.pc.caps(prefix, h, x, y, radius)
        del prefix
        # Independent checks at fixed ranks, map wrap and on each side of the mask.
        seq = np.r_[np.linspace(0, len(x)-1, 96, dtype=int),
                    np.argsort(abs(x-180.))[:8], np.flatnonzero(~accept)[:8]]
        check = np.unique(seq)
        with fits.open(o.raw(layer), memmap=True, do_not_scale_image_data=True) as hd:
            a, w = hd[0].data, WCS(hd[0].header)
            yy = w.world_to_pixel_values(x[check], y[check])[1]
            inside = p.whole_cap(yy, a.shape[0], radius, h["CDELT2"])
            test = check[inside]
            np.testing.assert_array_equal(accept[check[~inside]], False)
            if len(test):
                _, bad = p.audit.p.direct(x[test], y[test], a, w, radius, cover=layer == "mask4")
                np.testing.assert_array_equal(accept[test], ~bad)
        table = table.loc[accept].reset_index(drop=True)
        for j, tag in enumerate(tags):
            flow[tag].append(int((table.code == j).sum()))
        print(layer, len(table), flush=True)
    out = {}
    for j, tag in enumerate(tags):
        original = inputs[tag][0]
        merged = np.r_[original, table.i.values[table.code.values == j]]
        if len(np.unique(merged)) != len(merged):
            raise ValueError("overlapping positions")
        out[tag] = merged, np.asarray(flow[tag])
    return out


def read(tag, rows):
    cap = TAGS.index(tag) % 2
    with fits.open(o.raw(tag), memmap=True) as hd:
        t = hd[1].data
        y = t["DEC"][rows].astype(float)
        order = np.argsort(y, kind="stable")
        i = rows[order]
        ra, dec = t["RA"][i].astype(float), y[order]
        info = c.extra(hd, i)
        ids = i + 10**9 * cap
    if not (np.isfinite(ra + dec).all() and (info["weight"] > 0.).all() and
            (info["z"] > .4).all() and (info["z"] < 1.1).all()):
        raise ValueError("catalogue rows")
    return ids, ra, dec, info


def lookup(cache, ids, ra, dec, cap):
    """Verify identities and coordinates before reusing the earlier A fields."""
    q, fields = cache
    use = np.flatnonzero(q.id.values // 10**9 == cap)
    order = np.argsort(ids)
    idx = order[np.searchsorted(ids[order], q.id.values[use])]
    for actual, original in zip([ids, ra, dec], [q.id, q.ra, q.dec], strict=True):
        np.testing.assert_array_equal(actual[idx], original.values[use])
    return idx, fields[use]


def observe(tag, ids, x, y, cache, cat, tree, masks, maps, pool):
    n = len(x)
    field = np.empty((n, len(FIELDS)))
    old = np.zeros(n, dtype=bool)
    if tag in o.OPTICAL:
        i, field0 = lookup(cache, ids, x, y, TAGS.index(tag))
        old[i] = True
        field[i] = field0
    else:
        old[:] = True  # old randoms have no neighbour requirement
    fresh = np.flatnonzero(~old) if tag in o.OPTICAL else np.arange(n)
    for start in range(0, len(fresh), BATCH):
        i = fresh[start:start+BATCH]
        v = c.a.a.sample(x[i], y[i], masks, maps, pool)
        field[i] = v[:, :, 1, 0] - v[:, :, 1, 1]
        if (start // BATCH) % 5 == 0:
            print(tag, "aperture sites", start+len(i), "/", len(fresh), flush=True)
    if not np.isfinite(field).all():
        raise ValueError("map")
    j = np.unique(np.r_[np.linspace(0, n - 1, 128, dtype=int), np.argsort(abs(x - 180.))[:8],
                        fresh[:12], fresh[-12:]])
    ref = p.audit.w.pixels(x[j], y[j], masks, maps)
    err = abs(field[j] - (ref[:, :, 1, 0] - ref[:, :, 1, 1])).max()
    if err > 1.e-8:
        raise ArithmeticError("native aperture")
    clear = np.zeros(n, dtype=bool)
    for start in range(0, n, BATCH):
        k = slice(start, start+BATCH)
        radius, _, _ = c.a.radio(x[k], y[k], cat, tree)
        clear[k] = radius > 126.
    return old, field, clear, np.array([n, n-len(fresh), len(j), err])

def low_pair(h, comp):
    """Per-object coefficients for only the C=1 vs 2 term of the pair identity."""
    norm = np.bincount(h, weights=comp)
    n1 = np.bincount(h, weights=comp == 1.)
    n2 = np.bincount(h, weights=comp == 2.)
    return np.where(comp == 2., n1[h], np.where(comp == 1., -n2[h], 0.)) / norm[h]


def totals(group, ng, cap, data, field):
    if field.shape != (len(group), len(FIELDS)) or not np.isfinite(field).all():
        raise ValueError("aperture inputs")
    result = np.zeros((ng, len(MODES), COLS))
    if not len(group):
        return result
    h = c.strata(group, np.full(len(group), cap), data)
    comp, weight = data["weight_comp"], data["weight"]
    if np.any(comp != np.rint(comp)) or (comp < 1.).any():
        raise ValueError("noninteger completeness")
    for k, v in enumerate([np.ones(len(group)), c.normalize(h, comp), c.normalize(h, weight),
                           weight, comp, weight/comp, low_pair(h, comp), (comp >= 3.).astype(float)]):
        def tally(x):
            return np.bincount(group, weights=x, minlength=ng)
        r = result[:, k]
        r[:, 0] = tally(v)
        for j, y in enumerate(field.T):
            r[:, j + 1] = tally(v*y)
        r[:, -2] = tally(v*v)
        r[:, -1] = tally(abs(v-1.)/2.)
    for k in [1, 2]:
        np.testing.assert_allclose(result[:, k, 0], result[:, 0, 0], atol=1.e-7, rtol=1.e-11)
    np.testing.assert_allclose(result[:, 6, 0], 0., atol=1.e-7)
    return result


def selections(z, outside, clear, old):
    main = core(z)
    return [outside, main & outside, ~main & outside, (z < .45) & outside,
            (z >= 1.05) & outside, np.ones(len(z), bool), outside & clear, old & main & outside]


def build(tag, selected, cache, cat, tree, galaxy_clusters, masks, maps, pool):
    rows, flow = selected
    ids, x, y, data = read(tag, rows)
    cap = TAGS.index(tag) % 2
    old, field, clear, audit = observe(tag, ids, x, y, cache, cat, tree, masks, maps, pool)
    sep, _ = s.distance(x, y, galaxy_clusters)
    use = selections(data["z"], sep > 10., clear, old)
    levels, group = np.unique(2*s.rs.sky_blocks(x, y)+(data["ntile"] >= 3.), return_inverse=True)
    values = []
    for take in use:
        info = {k: v[take] for k, v in data.items()}
        values.append(totals(group[take], len(levels), cap, info, field[take]))
    result = np.stack(values, axis=1)
    # Raw (unlocalized) estimators have additive totals on disjoint subsamples.
    for k in [0, 3, 4, 5, 7]:
        for a, q, r in [(0, 1, 2), (2, 3, 4)]:
            np.testing.assert_allclose(result[:, a, k], result[:, q, k]+result[:, r, k],
                                       atol=2.e-7, rtol=1.e-10)
    return dict(levels=levels, values=result, flow=flow, audit=audit)


def path(tag):
    if tag not in TAGS:
        raise ValueError("unrecognized tracer")
    return b.BASE / ("lrg_parent_" + tag + ".npz")


def version(tag):
    modules = [p, o, d, d.im, d.im.x, c, p.audit.w, c.a, c.a.a, p.z.p, s, s.c, o.vd, o.cd,
               o.pc, b, b.pr, o.geo, o.rb, s.rs]
    prev = b.path(tag) if tag in b.CAPS else d.PATH
    return signature(Path(__file__), *[Path(m.__file__) for m in modules],
                     b.pr.DATA / "checksums.json", b.pr.DATA / "sources.json",
                     p.z.p.rp.files.FILES["nvss"], prev, tag, SAMPLES, MODES, FIELDS)


def fetch(tag, builder=None):
    if not path(tag).exists() and builder is None:
        raise ValueError("run lrg_parent_sums")
    a = b.pr.cached(path(tag), version(tag), builder)
    expected = len(a["levels"]), len(SAMPLES), len(MODES), COLS
    if a["values"].shape != expected or not np.isfinite(a["values"]).all():
        raise ValueError("unknown layout")
    return a


def merge(parts):
    """Keep actual NGC/SGC labels and allow cells shared by multiple samples."""
    levels = np.unique(np.concatenate([a["levels"] for a in parts]))
    total = np.zeros((len(levels), 2, 2, len(SAMPLES), len(MODES), COLS))
    for j, item in enumerate(parts):
        total[np.searchsorted(levels, item["levels"]), j//2, j%2] += item["values"]
    return levels, total


def verify(levels, values):
    data = c.t.inputs()
    masses = prior.z.prepare(data, "paired", "A", False, False).mass
    raw = c.arrays(data)[0]
    k = np.searchsorted(levels, data.levels)
    np.testing.assert_array_equal(levels[k], data.levels)
    old = values[k, :, :, -1].sum(axis=2)[:, :, :4, :5]
    ref = raw[:, [0, 2]][:, :, [0, 1, 2, 5]].sum(axis=3)[..., [0, 5, 6, 7, 8]]
    np.testing.assert_allclose(old, ref, atol=2.e-7, rtol=1.e-10)
    valid = masses > 0.
    n = old[valid, :, 0, 0].sum(axis=0)
    np.testing.assert_array_equal(n, [968105, 6411503])
    observed = old[valid, :, :2, 1] / old[valid, :, :2, 0]
    init, final = masses[valid] @ (observed[:, 0]-observed[:, 1]) / masses.sum()
    np.testing.assert_allclose([init, final-init], [.0213681174359, .0094824630839], atol=1.e-11)
    return dict(levels=len(masses), used=valid.sum(), a=n[0], r=n[1], initial=init,
                change=final-init, max_error=abs(old-ref).max())


def run(rebuild=False):
    parts, out = [], []
    need = [tag for tag in TAGS if not path(tag).exists() or rebuild]
    with ExitStack() as stack:
        if need:
            b.pr.check_inputs(need+b.LAYERS+FIELDS)
            selected = fresh_selection(need)
            cache = None
            if any(tag in o.OPTICAL for tag in need):
                q, _ = d.selected()
                image = d.collect(q)
                cache = q[["id", "ra", "dec"]], image[:, :, 1, 0]-image[:, :, 1, 1]
                del q, image, _
            cat = p.z.p.raw()
            tree = cKDTree(o.rb.xyz(cat["ra"], cat["dec"]))
            clusters = s.c.clusters()[1]
            masks, maps = d.im.images(stack)
            pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for tag in TAGS:
            def create():
                return build(tag, selected[tag], cache, cat, tree, clusters, masks, maps, pool)
            existed = path(tag).exists()
            item = fetch(tag, create)
            if rebuild and existed:
                check = create()
                for key in item:
                    np.testing.assert_array_equal(item[key], check[key])
            parts.append(item)
            n, reused, audit, error = item["audit"]
            count = item["values"][:, :, 0, 0].sum(axis=0).astype(int)
            names = ["positive", "old_mask", "new_geometry", "footprint", "sources", "inpaint"]
            out.append(dict(tag=tag, **dict(zip(names, item["flow"], strict=True)),
                    n=int(n), reused=int(reused), checked=int(audit), max_error=error,
                    **dict(zip(SAMPLES, count, strict=True)),
                    size=path(tag).stat().st_size, digest=signature(*item.values())))
            print(out[-1], flush=True)
    diag = verify(*merge(parts))
    print(diag, flush=True)
    if not rebuild:
        write("audit", out)
        write("agreement", [diag])


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true")
    run(parser.parse_args().rebuild)
