"""Z82. Keep ACT outcomes and anchors fixed when changing a radio label."""
import numpy as np
import pandas as pd
from . import radio_spectral_sites as h, radio_parity_sample as b
from . import racs_data as r
from .compact import write_csv

d,f,s,q=h.d,h.f,h.s,h.q
GRID=h.a.GRID
G={'raw':0.,'south':-.030846,'overlap':-.055126,'reverse':.030846,'twice':-.061692}
TASKS=['site','failed']
BANDS=['original','faint']


def write(name,z):
    write_csv(d.o.ROOT/'results'/('radio_act_phase_'+name+'.csv'),pd.DataFrame(z))


def adjust(alpha,odd,case):
    return alpha+G[case]*odd/d.RATIO


def phase(z,i):
    x,w,j=b.template(z['ra'][i],z['dec'][i])
    return x,w


def one(z,raw,tab,area,band):
    a=f.rows(z,raw,band,'main','mask')
    i=a.index
    ra,dec,flags,valid=h.queries(z,i)
    fail=(flags&4)==0
    info=h.query(tab,ra,dec,.5,False)
    cnt=h.partition(info,40.,valid,fail)
    hits=h.collapse(cnt,valid)
    y={key:a.y[:,j] for j,key in enumerate(a.names)}
    np.testing.assert_allclose(hits['fail'],-y['S_gap'],atol=1.e-12)
    np.testing.assert_allclose(hits['fail_source'],1.-y['S_on'],atol=1.e-12)
    np.testing.assert_allclose(y['F'],z['n_flux'][i])
    x,w=phase(z,i)
    v=pd.DataFrame(dict(area=area,band=band,nvss=z['n_row'][i],sumss=z['s_row'][i],
        ra=z['ra'][i],dec=z['dec'][i],flux=y['F'],alpha=y['alpha'],odd=x,even=w,
        site=hits['found_source'],failed=hits['fail_source'],clearance=y['S_gap'],
        nearby=hits['found_control'],off=hits['fail_control'],both=y['compact']))
    np.testing.assert_allclose(v.site+hits['rest_source'],v.failed)
    return v


def mask():
    tab=h.centers()['S']
    out=[]
    for name in d.AREAS:
        z,raw=d.collect(name)
        out.extend(one(z,raw,tab,name,k) for k in BANDS)
    v=pd.concat(out,ignore_index=True)
    if not v.nvss.is_unique or not v.sumss.is_unique or v.isna().any().any():
        raise ValueError('sample integrity')
    partner=r.collect('sumss')
    if np.intersect1d(partner['row'][r.primary(partner,'S2')],v.sumss).size:
        raise ValueError('coefficient training overlap')
    return v
