"""V3. DESI spectroscopic counts in the exact-N WH24 optical comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .trace_counts import EDGES,CUTS,load,table
from .matched_analysis import basic,OUT,holm
from .matched_rank import Contrast
from .balance import build,joint

SAMPLES={'spec':1,'photo':0}
RANKS=['M','M_at_B','B','B_at_M']
TESTS=['near','separated']
RINGS={'inner':(.2,3.),'outer':(3.,8.),'first':(8.,15.),'second':(15.,30.),
       'field':(8.,30.),'far':(30.,60.)}
BANDS={'central':(0.,.005),'wings':(.005,.01),'near':(0.,.01),
       'separated':(.01,.05),'adjacent':(.01,.025),'side':(.025,.05),
       'broad':(0.,.05),'tail':(.05,.08),'remote':(.08,np.inf),'all':(0.,np.inf)}


def mask(a,tag):
    return (a.spec.values==SAMPLES[tag])&basic(a)&a.ref.between(.48,1.).values


def bands(edges,bounds):
    values=np.r_[0.,edges]
    start,stop=[np.flatnonzero(values==key).item() for key in bounds]
    if start>=stop:
        raise ValueError('Empty window')
    return slice(start,stop)


def units(x,ratio,ring='field',window='separated',sign=None):
    i=bands(EDGES,RINGS[ring])
    j=bands(np.r_[CUTS,np.inf],BANDS[window])
    if sign is None:
        u=x[:,:,i,j,:].sum(axis=(2,3,4))
    else:
        u=x[:,:,i,j,sign].sum(axis=(2,3))
    return u[:,0],ratio*u[:,1]


def prepare(x,ratio,rings=None,windows=None,parts=False):
    y={}
    if rings is None:
        rings=RINGS
    if windows is None:
        windows=BANDS
    for r in rings:
        for b in windows:
            g,a=units(x,ratio,r,b)
            key=r+'_'+b
            y[key]=g-a
            if parts or r=='field':
                y[key+'_gal']=g
                y[key+'_back']=a
                for j,h in enumerate(['front','behind']):
                    d,v=units(x,ratio,r,b,j)
                    y[key+'_'+h]=d-v
    return pd.DataFrame(y)


def optical(a):
    b=a[['logM','bcg','z','guard8','guard30','Ngal','zmag','w1mag','logR','source']].copy()
    if np.isfinite(a.ref).all():
        b['ref']=a.ref
        b['dz']=(a.z-a.ref)/(1.+a.ref)
        b['abs_dz']=abs(b.dz)
        b['large_dz']=(b.abs_dz>=.01).astype(float)
    return b


def designs(a,extra=None,ranks=None):
    for r in (ranks if ranks is not None else RANKS):
        ordering='logM' if r.startswith('M') else 'bcg'
        if '_at_' in r or extra:
            style='spline' if '_at_' in r else 'z'
            yield r,build(a,ordering,style,extra=extra)
        else:
            yield r,Contrast(a,key=ordering)


def fit(a,y,extra=None,ranks=None):
    res={}
    weights=[]
    for r,d in designs(a,extra,ranks):
        z=d.evaluate(y)
        res[r]=z
        weights.append(dict(ordering=r,**d.meta))
    return res,weights


def main():
    a=table()
    x,ratio=load(a)
    rows=[]
    profiles=[]
    check=[]
    stats=[]
    cov=[]
    for tag in SAMPLES:
        keep=mask(a,tag)
        q=a[keep].reset_index(drop=True)
        y=prepare(x[keep],ratio,parts=True)
        opt=optical(q)
        v=pd.concat([opt,y],axis=1)
        results,weights=fit(q,v)
        stats.extend(dict(cohort=tag,**d) for d in weights)
        print(tag,len(q),flush=True)
        for ordering,f in results.items():
            for j,key in enumerate(f.names):
                output=dict(cohort=tag,ordering=ordering,field=key,estimate=f.mean[j],se=f.se[j],
                            average=v[key].mean(),blocks=len(f.block))
                if key in opt:
                    check.append(output)
                else:
                    profiles.append(output)
            if ordering not in ['M','M_at_B']:
                continue
            for band in TESTS:
                k=f.names.index('field_'+band)
                z=f.mean[k]/f.se[k]
                p=t.cdf(z,len(f.block)-1) if band=='separated' else 2*t.sf(abs(z),len(f.block)-1)
                background=v['field_'+band+'_back'].mean()
                rows.append(dict(cohort=tag,ordering=ordering,window=band,n=len(q),blocks=len(f.block),
                                  estimate=f.mean[k],se=f.se[k],t=z,p=p,
                                  data_mean=v['field_'+band+'_gal'].mean(),random_mean=background,
                                  fraction=f.mean[k]/background,
                                  dlogM=f.mean[f.names.index('logM')],dB=f.mean[f.names.index('bcg')]))
        M,S,b=joint(list(results.values()),['field_'+r for r in TESTS])
        S=S.reshape(len(b),-1)
        V=S.T@S*len(b)/(len(b)-1)
        names=[r+'_'+k for r in TESTS for k in results]
        for k,name in enumerate(names):
            cov.append(dict(cohort=tag,quantity=name,**dict(zip(names,V[k]))))
    s=pd.DataFrame(rows)
    s['holm_8']=holm(s.p.values)
    print(s.round(6).to_string(index=False))
    for key,tb in [('primary',s),('fields',profiles),('balance',check),('support',stats),('cov',cov)]:
        pd.DataFrame(tb).to_csv(OUT/('trace_'+key+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    main()
