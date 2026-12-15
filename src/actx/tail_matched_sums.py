"""Z141. Compare identically compensated ACT y and ACT convergence at the same pixels."""
from pathlib import Path
import numpy as np
import pandas as pd

from . import tail_matched_sky as m
from .compact import signature, write_csv

a, q, s, w = m.a, m.q, m.s, m.w
tc, im = s.tc, m.im
BASE = a.BASE.with_name('matched.npz')
NEW = ['k_'+k for k in m.KEYS] + ['k_ideal']
FIELDS = a.FIELDS + NEW
TAGS = ['cap', 'center']


def selected(sky):
    s.s.pr.check_inputs(s.c.o.OPTICAL+im.x.FILES+im.MAPS)
    previous = a.fetch()
    blocks, cell, ra, dec, cap, per, info, fields = s.original()
    np.testing.assert_array_equal(blocks, previous['blocks'])
    clear, _ = a.mask15(ra, dec)
    valid = q.paired(ra, dec, sky)[0]
    i = np.flatnonzero(valid & clear)
    y, audit = a.sky_pixels(ra[i],dec[i],w.design())
    safe = (y[:,5]==0.)
    i = i[safe]
    if len(i) != previous['edge'][3]:
        raise ArithmeticError('changed selection')
    valid, low, _ = a.lens(ra[i], dec[i], sky)
    np.testing.assert_array_equal(valid, True)
    original = np.column_stack([fields[i][:,[s.Y.index(k) for k in a.A21]], y[safe,:4], low])
    data = {k:x[i] for k,x in info.items()}
    check, diag = s.reduce(blocks, cell[i], cap[i], per[i], data, valid, original)
    np.testing.assert_allclose(check, previous['both'], atol=1.1e-8, rtol=0.)
    np.testing.assert_array_equal(diag, previous['both_meta'])
    return blocks,cell[i],ra[i],dec[i],cap[i],per[i],data,original,y[safe,4],audit


def residual(x,y):
    delta = x-y
    return np.array([len(y), np.sqrt(np.mean(x*x)),np.sqrt(np.mean(y*y)),np.sqrt(np.mean(delta*delta)),
         np.mean(delta), np.quantile(abs(delta),.95), abs(delta).max(), np.corrcoef(x,y)[0,1]])


def build():
    m.available(12.)
    sky = m.release()
    blocks,cell,ra,dec,cap,per,info,original,counts,audit = selected(sky)
    safe = m.full_caps(sky['mv','mask'],m.L.loc(ra,dec))
    check_mask = m.check_mask(sky,ra,dec,safe)
    print('center and full supported', len(ra), safe.sum(), 'mask checks',check_mask, flush=True)
    if safe.sum() < 1000 or check_mask[2] == 0:
        raise ArithmeticError('too little support')
    window = w.design()
    native, checks = m.native(sky,ra,dec,counts,window)
    ideal = m.analytic(sky,ra,dec,window)
    observed = np.column_stack([original,native,ideal])
    data = dict(blocks=blocks, synthesis=checks, coverage=check_mask, aperture=audit)
    for name,use in zip(TAGS,[safe,np.ones(len(ra),bool)],strict=True):
        value, meta = s.reduce(blocks,cell,cap,per,info,use,observed)
        value[...,9:] = np.round(value[...,9:],decimals=8)
        data[name], data[name+'_meta'] = value, meta
        data[name+'_residual'] = residual(native[use,0], ideal[use])
    verify(data)
    return data


def verify(d):
    old = a.fetch()
    np.testing.assert_array_equal(d['blocks'],old['blocks'])
    np.testing.assert_array_equal(d['center_meta'],old['both_meta'])
    np.testing.assert_allclose(d['center'][...,:len(a.FIELDS)+1],old['both'],atol=1.1e-8,rtol=0.)
    if np.any(d['cap_meta'][...,0] > d['center_meta'][...,0]):
        raise ArithmeticError('unmatched selection')
    for tag in TAGS:
        r = d[tag+'_residual']
        if r[0] != d[tag+'_meta'][0,:,0].sum() or r[7] < .98:
            raise ArithmeticError('pixel or sample mismatch')
        raw = d[tag]
        np.testing.assert_allclose(raw[0], raw[1:].sum(axis=0), atol=1.e-7)
        np.testing.assert_allclose(raw[:,:,tc.TERMS.index('d32'),1:]-raw[:,:,tc.TERMS.index('d21'),1:],
                      raw[:,:,tc.TERMS.index('curve'),1:],atol=4.e-8)


def version():
    return signature(Path(__file__), Path(m.__file__), q.version(), a.version(), FIELDS, TAGS)


def fetch(create=None):
    if not BASE.exists() and create is None:
        raise ValueError('run tail_matched_sums')
    d = s.s.pr.cached(BASE, version(), create)
    verify(d)
    return d

def write(name, rows):
    write_csv(w.ROOT/'results'/('tail_matched_'+name+'.csv'), pd.DataFrame(rows))


def run(rebuild=False):
    d = fetch(build)
    if rebuild:
        current = build()
        for k, v in current.items():
            np.testing.assert_allclose(v, d[k], atol=5.e-8, rtol=0.)
        return
    rows = []
    for tag in TAGS:
        for j, cut in enumerate(s.CUTS):
            x = d[tag][j]
            y = d[tag+'_meta'][j]
            mass = x[:,tc.TERMS.index('curve'),0]
            rows.append(dict(sample=tag,cut=cut, **dict(zip(tc.META,y.sum(axis=0),strict=True)),
               support=(mass>0.).sum(), weight=mass.sum(), effective=mass.sum()**2/(mass@mass),
               maximum=mass.max()/mass.sum()))
    checks = []
    keys = ['lmax','pixels','error','direct','direct_error','rounding']
    for name,v in zip(m.KEYS,d['synthesis'],strict=True):
        checks.append(dict(field=name,**dict(zip(keys,v,strict=True))))
    errors = ['n','rms','ideal','residual','mean','p95_abs','max_abs','correlation']
    residuals = [dict(sample=t,**dict(zip(errors,d[t+'_residual'],strict=True))) for t in TAGS]
    coverage = dict(zip(['sites','passed','pixels','extra_rejects'],d['coverage'],strict=True))
    write('synthesis',checks)
    write('support',rows)
    write('residual',residuals)
    write('mask',[coverage])
    print('bytes',BASE.stat().st_size, 'mask',coverage)
    print(pd.DataFrame(residuals).to_string(index=False))


if __name__ == '__main__':
    import argparse
    parse = argparse.ArgumentParser(description=__doc__)
    parse.add_argument('--rebuild',action='store_true')
    run(parse.parse_args().rebuild)
