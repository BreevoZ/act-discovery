"""Z136. Compare microwave y, stacked convergence and null maps at identical LRGs."""
from pathlib import Path
import numpy as np
import pandas as pd

from . import dipole_maps as maps, radio_increment as v, tail_lensing_sums as s
from .compact import signature, write_csv

c, z, t, tc = v.c, v.z, v.t, s.tc
p = s.p
BASE = s.BASE/'shape.npz'
BATCH = 60000
ACT = [(k, 'low') for k in maps.KEYS] + [('mv', 'long'), ('mv', 'main')]
PLANCK = ['MV_low', 'MV_long', 'PP_low', 'TT_low', 'MV_mf']
Y = [f'{k}_{int(round(10*r))}' for r in v.p.d.RADII for k in v.MAPS]
A_NAMES = Y + [k+'_'+b for k, b in ACT] + ['mv_center', 'mv_control']
B_NAMES = A_NAMES + ['pr_'+k for k in PLANCK] + ['pr_center', 'pr_control']
FIELDS = dict(original=Y, act=A_NAMES, joint=B_NAMES)
CUTS = ['all', 'one', 'two', 'three_plus']


def direct(alm, maximum, where):
    """Independent normalized associated-Legendre recursion for a few coordinates."""
    if len(alm) != (maximum+1)*(maximum+2)//2:
        raise ValueError('triangular coefficients')
    x = np.cos(where[:, 0])
    zeta = np.sin(where[:, 0])*np.exp(1j*where[:, 1])
    v0 = np.full((len(x), 1), 1./np.sqrt(4.*np.pi), dtype=complex)
    v1 = np.zeros((len(x), 0), dtype=complex)
    out = v0[:, 0].real * alm[0].real
    for ell in range(1, maximum+1):
        m = np.arange(ell+1)
        idx = ell + m * (2*maximum+1-m) // 2
        a = np.empty((len(x), ell+1), complex)
        a[:, -1] = -np.sqrt((2.*ell+1.)/(2.*ell))*zeta*v0[:, -1]
        a[:, -2] = np.sqrt(2.*ell+1.)*x*v0[:, -1]
        if ell > 1:
            den = ell**2 - m[:-2]**2
            fac = np.sqrt((4.*ell*ell-1.) / den)
            back = np.sqrt((((ell-1)**2-m[:-2]**2) * (2.*ell+1.))/((2.*ell-3.)*den))
            a[:, :-2] = fac * x[:, None] * v0[:, :-1] - back * v1
        out += (a[:, 0]*alm[ell]).real + 2.*(a[:, 1:] @ alm[idx[1:]]).real
        v1, v0 = v0, a
    return out


def original():
    data = t.inputs()
    mass = z.prepare(data, 'paired', 'A', False, False).mass
    ra, dec, cap, info, image = c.galaxy('A')
    level = 2 * v.p.s.rs.sky_blocks(ra, dec) + (info['ntile'] >= 3.)
    i = np.flatnonzero(np.isin(level, data.levels[mass > 0.]))
    i = i[v.p.s.distance(ra[i], dec[i], v.p.s.c.clusters()[1])[0] > 10.]
    group = np.searchsorted(data.levels, level[i])
    per = mass[group]/np.bincount(group)[group]
    values = (image[i, :, :, 0] - image[i, :, :, 1]).transpose(0, 2, 1).reshape(len(i), -1)
    blocks, cell = np.unique(data.levels//2, return_inverse=True)
    return blocks, cell[group], ra[i], dec[i], cap[i], per, {k: a[i] for k, a in info.items()}, values


def positions(ra, dec):
    lon = (ra[:, None] + p.r.g.OFFSET[None, :]/(60.*np.cos(np.deg2rad(dec))[:, None])) % 360.
    lat = np.broadcast_to(dec[:, None], lon.shape)
    return maps.L.loc(lon.ravel(), lat.ravel()), p.pr.galactic(lon.ravel(), lat.ravel())


def audit(where, coeff, field, entries, tag):
    pick = np.linspace(0, len(where)-1, 10, dtype=int)
    ref = direct(*coeff, where[pick])
    np.testing.assert_allclose(field[pick], ref, atol=3.e-9, rtol=0.)
    entries.append([tag, len(pick), np.max(abs(field[pick]-ref))])


def project(w, j, sel, values):
    """Evaluate the same map at two sets of centers and matched controls."""
    raw = np.zeros_like(w)
    raw.flat[sel] = values
    if (j[w == 0.] != 0.).any():
        raise ValueError('non-nested windows')
    return p.r.pair(w, raw), p.r.pair(j, raw), raw[:, 0]


def observe(ra, dec, fields, act, planck):
    both = np.zeros((len(ra), len(B_NAMES)))
    first = np.zeros((len(ra), len(A_NAMES)))
    first[:, :len(Y)] = both[:, :len(Y)] = fields
    valid = np.zeros((len(ra), 2), dtype=bool)
    entries = []
    for start in range(0, len(ra), BATCH):
        sl = slice(start, start+BATCH)
        ac, ga = positions(ra[sl], dec[sl])
        n = len(ra[sl])
        mask = maps.valid(act, ac).reshape(n, -1)
        w = p.r.weights(mask)
        j = p.r.weights(mask & p.pr.mask(ga).reshape(n, -1))
        valid[sl, 0], valid[sl, 1] = w[:, 0] > 0., j[:, 0] > 0.
        if not np.any(w):
            continue
        sel = np.flatnonzero(w)
        check = not entries
        for k, (name, band) in enumerate(ACT):
            loc = ac[sel]
            x = maps.field(act, name, band, loc, epsilon=1.e-10)
            if check:
                ell, raw = act[name, 'alm']
                taper = maps.L.taper(band)
                keep = ell < len(taper)
                coeff = raw[keep]*taper[ell[keep]], len(taper)-1
                audit(loc, coeff, x, entries, len(Y)+k)
            a, b, center = project(w, j, sel, x)
            first[sl, len(Y)+k] = a
            both[sl, len(Y)+k] = b
            if k == 0:
                first[sl, len(A_NAMES)-2:len(A_NAMES)] = np.column_stack([center, center-a])
                both[sl, len(A_NAMES)-2:len(A_NAMES)] = np.column_stack([center, center-b])
        idx = np.flatnonzero(j)
        if len(idx):
            loc = ga[idx]
            for k, key in enumerate(PLANCK):
                coeff = planck[key]
                x = p.pr.synth(coeff[0], loc, coeff[1], epsilon=1.e-10)
                if len(entries) == len(ACT)+k:
                    audit(loc, coeff, x, entries, len(A_NAMES)+k)
                b, _, center = project(j, j, idx, x)
                both[sl, len(A_NAMES)+k] = b
                if k == 0:
                    both[sl, -2:] = np.column_stack([center, center-b])
        if start % (3*BATCH) == 0:
            print(start+n, '/', len(ra), valid[:start+n].sum(axis=0), flush=True)
    if len(entries) != len(ACT)+len(PLANCK):
        raise ArithmeticError('missing harmonic checks')
    return first, both, valid, np.asarray(entries)

def reduce(blocks, cell, cap, per, info, valid, field):
    keep = np.flatnonzero(valid)
    code = c.strata(cell[keep], cap[keep], {k: x[keep] for k, x in info.items()})
    out, diag = [], []
    for k in range(len(CUTS)):
        local = np.ones(len(keep), dtype=bool) if k == 0 else np.minimum(info['ntile'][keep], 3) == k
        i = keep[local]
        h = np.unique(code[local], return_inverse=True)[1]
        a, b = tc.reduce(cell[i], len(blocks), h, info['weight_comp'][i], field[i], per[i])
        out.append(a)
        diag.append(b)
    np.testing.assert_allclose(sum(out[1:]), out[0], atol=3.e-7)
    np.testing.assert_allclose(sum(diag[1:]), diag[0], atol=1.e-8)
    return np.stack(out), np.stack(diag)


def verify(data):
    old = pd.read_csv(z.ROOT/'results'/'radio_tail_effects.csv')
    old = old[old.limit == 0.]
    fold = t.assignment(2*data['blocks'])[0]
    match = dict(direct='direct', small='max2', large='high',
                 **{key: 'three_'+key for key in tc.TRIPLET}, **{key: key for key in tc.FOUR})
    for name, label in match.items():
        x = data['original'][0, :, tc.TERMS.index(name)]
        for j, area in enumerate(v.REGIONS):
            target = old[(old.area == area) & (old.metric == label)]
            val = x[(fold == j) | (j == 2)].sum(axis=0)
            names = [k+'_'+str(int(round(10*r))) for k, r in zip(target.field, target.radius, strict=True)]
            np.testing.assert_array_equal(names, Y)
            np.testing.assert_allclose(val[1:]/val[0], target.value, atol=2.e-10)
    for tag in ['act', 'joint']:
        for keys in [('mv_low', 'mv_center', 'mv_control')] + (
                [('pr_MV_low', 'pr_center', 'pr_control')] if tag == 'joint' else []):
            a, b, c0 = [data[tag][..., 1+FIELDS[tag].index(k)] for k in keys]
            np.testing.assert_allclose(a, b-c0, atol=4.e-8)


def build():
    pr = s.pr
    pr.check_inputs(c.o.OPTICAL)
    blocks, cell, ra, dec, cap, per, info, fields = original()
    print('before lens mask', len(ra), flush=True)
    data = dict(blocks=blocks)
    def add(name, select, y):
        a, b = reduce(blocks, cell, cap, per, info, select, y)
        # Only synthesized numerators are rounded, once per block and term.
        a[..., 1+len(Y):] = np.round(a[..., 1+len(Y):], decimals=8)
        data[name] = a
        data[name+'_meta'] = b
    add('original', np.ones(len(ra), bool), fields)
    act = maps.release()
    first, both, valid, audit = observe(ra, dec, fields, act, p.maps())
    data['audit'] = audit
    add('act', valid[:, 0], first)
    add('joint', valid[:, 1], both)
    verify(data)
    return data


def version():
    return signature(Path(__file__), *[Path(m.__file__) for m in
            [s, p, s.pr, v, v.p, v.p.d, c, z, t, maps, maps.L, maps.A, tc]],
            maps.MANIFEST, v.p.d.PATH, s.version(), FIELDS)


def fetch(create=None):
    if not BASE.exists() and create is None:
        raise ValueError('run tail_shape_sums')
    data = s.pr.cached(BASE, version(), create)
    verify(data)
    return data


def run(rebuild=False):
    cached = fetch(build)
    if rebuild:
        current = build()
        for key, x in cached.items():
            np.testing.assert_allclose(current[key], x, atol=1.1e-8 if key != 'audit' else 3.e-9, rtol=0.)
    rows = []
    for tag in FIELDS:
        for k, cut in enumerate(CUTS):
            meta = cached[tag+'_meta'][k]
            x = cached[tag][k]
            def exposure(label):
                return x[:, tc.TERMS.index(label), 0]
            row = dict(tag=tag, cut=cut, cells=(meta[:, 0]>0.).sum(), **dict(zip(tc.META, meta.sum(axis=0), strict=True)))
            for label in ['unit', 'curve', 'four_curve']:
                q = exposure(label)
                row.update({label+'_mass': q.sum(), label+'_cells': (q>0).sum(),
                            label+'_effective': q.sum()**2/(q@q)})
            rows.append(row)
    print('bytes', BASE.stat().st_size, 'checks', cached['audit'][:, 1].sum(),
          'errors', cached['audit'][:, 2].max(), flush=True)
    if not rebuild:
        audit = [dict(field=B_NAMES[int(i)], n=n, error=error) for i, n, error in cached['audit']]
        for suffix, table in [('support', rows), ('audit', audit)]:
            write_csv(z.ROOT/('results/tail_shape_'+suffix+'.csv'), pd.DataFrame(table))


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
