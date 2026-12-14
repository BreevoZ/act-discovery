"""Z135. Compact northern Planck PR4 lensing sums on DESI completeness classes."""
from pathlib import Path
import numpy as np
import pandas as pd

from . import selection_planck as p, pair_reference as pr, tail_contrasts as tc, lensing
from .compact import signature, write_csv

FIELDS = p.SCIENCE + ['MV_plus_mf', 'MV_minus_mf', 'MV_center']
TAGS = ['lrg', 'elg']
CUTS = ['all', 'above30', 'one', 'two', 'three_plus']
SHIFTS = p.SHIFTS[1:]
COLS = ['offset', 'at_origin']
BATCH = 75000
BASE = p.ROOT / 'tail'
SURVEYS = [tag+'_'+side for tag in TAGS for side in ['ngc', 'sgc']]


def direction(tab, shift=0):
    where = p.coords(tab, shift)
    return where, p.pr.mask(where).reshape(len(tab), -1)


def evaluate(alm, where, w):
    i = np.flatnonzero(w)
    x = np.zeros_like(w)
    if len(i):
        x.flat[i] = p.pr.synth(alm[0], where[i], alm[1], epsilon=1.e-10)
    if not np.all(np.isfinite(x)):
        raise ValueError('nonfinite convergence')
    return p.r.pair(w, x), p.r.pair(-w[:, 1:], x[:, 1:])


def footprints(mask, shift=None):
    merged = mask if shift is None else mask & shift
    weight = p.r.weights(merged)
    use = weight[:, 0] > 0.
    return weight, use


def compute(tab, sky, shift):
    """For each displaced direction recompute the unshifted value with identical controls."""
    size = len(tab)
    raw = np.zeros((size, len(FIELDS) if shift == 0 else 2))
    flag = np.zeros(size, dtype=bool)
    for start in range(0, size, BATCH):
        sel = slice(start, start+BATCH)
        a = tab.iloc[sel]
        base, mask = direction(a)
        if shift == 0:
            w, keep = footprints(mask)
            mv, ctrl = evaluate(sky['MV_low'], base, w)
            vals = dict(MV_low=mv, MV_ctrl=ctrl)
            vals.update({name: evaluate(sky[name], base, w)[0] for name in p.SCIENCE[1:-1]})
            vals.update(MV_plus_mf=mv+vals['MV_mf'], MV_minus_mf=mv-vals['MV_mf'], MV_center=mv+ctrl)
            raw[sel] = np.column_stack([vals[k] for k in FIELDS])
        else:
            loc, rot = direction(a, shift)
            w, keep = footprints(mask, rot)
            raw[sel, 0] = evaluate(sky['MV_low'], loc, w)[0]
            raw[sel, 1] = evaluate(sky['MV_low'], base, w)[0]
        flag[sel] = keep
    return raw, flag


def selection(d, valid):
    tab = d.loc[valid]
    selected = tab.groupby('block').id.transform('size').values >= p.r.MIN
    keep = np.flatnonzero(valid)[selected]
    if not len(keep):
        raise ValueError('no eligible cells')
    return keep


def sums(tab, raw, flag, blocks, cut):
    keep = flag.copy()
    if cut == 'above30':
        keep &= tab.dec.values > 30.
    i = selection(tab, keep)
    if cut in CUTS[2:]:
        i = i[np.minimum(tab.ntile.values[i], 3) == CUTS.index(cut)-1]
    d = tab.iloc[i].copy()
    h = p.lr.strata(d)[-1]
    cell = np.searchsorted(blocks, d.block.values)
    np.testing.assert_array_equal(blocks[cell], d.block.values)
    result, audit = tc.reduce(cell, len(blocks), h, d.C.values, raw[i])
    # Round summed numerators once, with no rounding in per-object normalizations.
    result[..., 1:] = np.round(result[..., 1:], decimals=8)
    return result, audit


def directions_check(tab, values, keep, sky):
    i = selection(tab, keep)
    idx = i[np.linspace(0, len(i)-1, 128, dtype=int)]
    d = tab.iloc[idx]
    where, mask = direction(d)
    w, good = footprints(mask)
    if not good.all():
        raise ValueError('check selection')
    # Existing Z5a independent pairing routine uses less stringent synthesis precision.
    paired, ctrl = p.pair(sky['MV_low'], where, w)
    cols = [FIELDS.index(k) for k in ['MV_low', 'MV_ctrl', 'MV_center']]
    np.testing.assert_allclose(values[idx][:, cols], np.column_stack([paired, ctrl, paired+ctrl]),
                               atol=5.e-9, rtol=0.)
    return len(idx)


def build(tab, shift, sky):
    blocks = np.unique(tab.block)
    values, keep = compute(tab, sky, shift)
    checked = directions_check(tab, values, keep, sky) if not shift else 0
    part = [sums(tab, values, keep, blocks, cut) for cut in (CUTS if not shift else CUTS[:1])]
    out = dict(blocks=blocks, total=np.stack([u[0] for u in part]),
               meta=np.stack([u[1] for u in part]), checks=np.array(checked))
    return out


def location(tag, shift):
    if tag not in TAGS or shift not in p.SHIFTS:
        raise ValueError('unknown selection')
    return BASE / f'{tag}_{shift:+03d}.npz'


def version():
    return signature(Path(__file__), *[Path(m.__file__) for m in
               [tc, p, p.pr, p.r, p.lr, p.dm, p.vd, lensing]],
               pr.DATA / 'checksums.json', pr.DATA / 'sources.json',
               *(p.pr.FOLDER/(k+'.npz') for k in ['mask', 'dat_MV', 'mf_MV', 'dat_TT', 'dat_PP', 'act_parent']))


def fetch(tag, shift, spec, create=None):
    path = location(tag, shift)
    if not path.exists() and create is None:
        raise ValueError('run tail_lensing_sums first')
    x = pr.cached(path, signature(spec, tag, shift), create)
    if x['total'].shape != (len(CUTS) if not shift else 1, len(x['blocks']), len(tc.TERMS),
                            1+(len(FIELDS) if not shift else 2)):
        raise ValueError('wrong table shape')
    return x

def verify(tag, item):
    old = pd.read_csv(p.OUT/'selection_cells.csv')
    old = old[(old.survey == tag) & (old.block >= 19000) & (old.part == 'all')]
    for scheme, label in [('unit', 'unit'), ('exact', 'direct')]:
        a = old[old.scheme == scheme].sort_values('block')
        sums = item['total'][0, :, tc.TERMS.index(label)]
        take = sums[:, 0] > 0.
        np.testing.assert_array_equal(item['blocks'][take], a.block)
        np.testing.assert_array_equal(sums[take, 0], a.n)
        np.testing.assert_allclose(sums[take, 1:]/sums[take, :1], a[FIELDS].values,
                                   atol=5.e-9, rtol=0.)
    return 2 * len(a) * len(FIELDS)


def run(rebuild=False):
    spec = version()
    need = any(not location(tag, shift).exists() for tag in TAGS for shift in p.SHIFTS)
    if need or rebuild:
        pr.check_inputs(SURVEYS)
        tab = p.select()
        tab = tab[tab.dec > 25.]
        sky = p.maps()
        print('northern candidates', len(tab), flush=True)
    rows = []
    for tag in TAGS:
        if need or rebuild:
            data = tab[tab.tracer == p.r.TAGS.index(tag)]
        for shift in p.SHIFTS:
            def create():
                x = build(data, shift, sky)
                if shift == 0:
                    verify(tag, x)
                return x
            item = fetch(tag, shift, spec, create)
            if rebuild:
                recomputed = create()
                for name, v in item.items():
                    if name == 'total':
                        np.testing.assert_allclose(v, recomputed[name], atol=1.1e-8, rtol=1.e-12)
                    else:
                        np.testing.assert_array_equal(v, recomputed[name])
            prior = verify(tag, item) if shift == 0 else 0
            meta = item['meta'][0]
            rows.append(dict(tag=tag, shift=shift, n=int(meta[:, 0].sum()),
                         cells=(meta[:, 0] > 0).sum(), previous=prior, checks=int(item['checks']),
                         bytes=location(tag, shift).stat().st_size, digest=signature(*item.values())))
            print(tag, shift, rows[-1]['n'], rows[-1]['cells'], 'verified', prior, flush=True)
    if not rebuild:
        write_csv(p.OUT/'tail_lensing_audit.csv', pd.DataFrame(rows))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
