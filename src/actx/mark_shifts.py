"""Displace optical directions along parallels. Each shift shares the sky, use as diagnostics."""
from time import monotonic
import numpy as np
import pandas as pd
from .mark_sample import sample
from .mark_pressure import sky,KEYS
from .cap_mask import good_caps
from .mark_stats import run
from . import lensing
from .bridge_measure import atomic
from .fetch import ROOT,DERIVED

SHIFTS=np.r_[-np.arange(12,0,-1),np.arange(1,13)]*.25+np.r_[-np.ones(12),np.ones(12)]*.50


def measure(a,stem='mark'):
    src=a[a.primary].copy().reset_index(drop=True)
    src=src[lensing.mask_values('baseline',src.ra.values,src.dec.values)[0]>.99].reset_index(drop=True)
    ra=((src.ra.values[None,:]+SHIFTS[:,None])%360.).ravel()
    dec=np.tile(src.dec.values,len(SHIFTS))
    ok=(lensing.mask_values('baseline',ra,dec)[0]>.99)
    print('valid lensing',ok.sum(),flush=True)
    use=np.flatnonzero(ok)
    ok[use]=good_caps('mask4',ra[use],dec[use],np.full(len(use),17.))
    print('joint overlap',ok.sum(),flush=True)
    d=pd.DataFrame(dict(ra=ra[ok],dec=dec[ok]))
    controls=sky(d,KEYS)
    fields={k:v[:,0]-v[:,2] for k,v in controls.items()}
    if stem=='member':
        fields['outer']=controls['cib4'][:,8]
        fields['core']=controls['cib4'][:,0]
    fields['kappa']=lensing.filtered('baseline','main',lensing.loc(ra[ok],dec[ok]))
    atomic(DERIVED/f'{stem}_shifts.npz',dirs=SHIFTS,ok=ok.reshape(len(SHIFTS),-1),ids=src.id.values,**fields)
    return src


def tests(src,stem='mark'):
    out=[]
    with np.load(DERIVED/f'{stem}_shifts.npz') as data:
        np.testing.assert_equal(src.id.values,data['ids'])
        active=data['ok']
        fields=[*KEYS,'kappa']
        if stem=='member':
            fields+=['outer','core']
        full=np.zeros((*active.shape,len(fields)))
        full[active]=np.stack([data[k] for k in fields],axis=1)
        for j,dra in enumerate(data['dirs']):
            values=pd.DataFrame(full[j],columns=fields)
            df,_,_=run(src,values,active[j],tag='shift',score='S' if stem=='mark' else 'logN')
            out.append(df.assign(shift=dra))
    return pd.concat(out,ignore_index=True)


def main():
    t=monotonic()
    a=sample()
    src=measure(a)
    result=tests(src)
    result.to_csv(ROOT/'results/mark_shifts.csv',index=False,float_format='%.11g')
    print('seconds',round(monotonic()-t,1))
    print(result.assign(z=result.estimate/result.se).groupby('quantity').z.agg(['min','max','std','mean']))


if __name__=='__main__':
    main()
