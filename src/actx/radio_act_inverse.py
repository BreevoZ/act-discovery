"""Z83. Profile an equivalent shift of a spectral predictor, holding ACT fixed."""
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import t
from . import radio_act_phase as m
from .compact import write_csv

b=m.b
s,f,r,q,d=b.s,b.f,b.r,b.q,b.d
RATIO=np.log(1400./887.5)
G=np.arange(-40,25,dtype=float)/200.
LABELS=['site','failed','off','nearby','clearance']


def triples(v):
    """Match on *both* public row numbers and the RACS identifier."""
    zz=[]
    for tag in ['nvss','sumss']:
        z=r.collect(tag)
        i=(z['back']&(z['n']==1)&(z['near']>90.)&(z['sep']<=10.))
        tab=pd.DataFrame(dict(ref_id=z['ref_id'][i],radio=z['flux'][i],
             **{tag:z['row'][i],tag+'_flux':z['p_flux'][i]}))
        if not tab[tag].is_unique or not tab.ref_id.is_unique:
            raise ValueError('triple identity')
        zz.append(tab)
    pairs=zz[0].merge(zz[1],on=['ref_id','radio'],validate='one_to_one')
    w=v.merge(pairs,on=['nvss','sumss'],validate='one_to_one')
    if (w.radio<15.).any():
        raise ValueError('unexpected reference limit')
    np.testing.assert_array_equal(w.flux,w.nvss_flux)
    np.testing.assert_allclose(w.alpha,d.alpha(w.nvss_flux,w.sumss_flux),rtol=0.,atol=1.e-10)
    w['alternate']=np.log(w.flux/w.radio)/RATIO
    return w


def cells(v):
    edges=np.r_[f.EDGES[:-1],s.EDGES]
    j=np.searchsorted(edges,v.flux,side='right')-1
    if np.any((j<0)|(j>=len(edges)-1)):
        raise ValueError('out of range')
    return s.region(v.ra.values)*100+(v.area=='north').values*10+j


def design(v,g,case):
    flux=v.flux.values
    odd=v.odd.values
    alpha=(v.alternate.values+g*odd/RATIO if case=='racs'
           else v.alpha.values+g*odd/d.RATIO)
    if case=='linear':
        x=np.column_stack([m.features(flux)[:,1:],alpha])
    elif case=='uncapped':
        u=np.log(flux/50.)
        a=alpha+.7
        h=np.maximum(a-.2,0.)
        x=np.column_stack([u,u*u,a,a*a,u*a,h,u*h])
    else:
        x=m.features(flux,alpha)[:,1:]
    return np.column_stack([odd,v.even,x])


def components(a,lo,hi):
    """Closed components where zero belongs to a polygonal confidence band."""
    if len(a)<2 or np.any(np.diff(a)<=0.) or np.any(lo>hi) or not np.isfinite([a,lo,hi]).all():
        raise ValueError('invalid band')
    out=[]
    for i in range(len(a)-1):
        low,high=0.,1.
        # Both interpolants must be nonpositive.
        for x,y in [(lo[i],lo[i+1]),(-hi[i],-hi[i+1])]:
            if min(x,y)>0.:
                low=2.
            elif x>0.:
                low=max(low,x/(x-y))
            elif y>0.:
                high=min(high,x/(x-y))
        if high>=low:
            scale=a[i+1]-a[i]
            out.append((a[i]+scale*low,a[i]+scale*high))
    return combine(out)


def combine(sections):
    out=[]
    for a,b in sorted(sections):
        if out and out[-1][1]+1.e-12>=a:
            out[-1]=(out[-1][0],max(out[-1][1],b))
        else:
            out.append((a,b))
    return out


def roots(x):
    z=components(G,x,x)
    return len(z),z[0][0] if len(z)==1 and z[0][0]==z[0][1] else np.nan


def direct(v,case,y,g):
    """Independent FWL residualization and QR/SVD solution at full support."""
    x=design(v,g,case)
    a=np.c_[x,y]
    _,k=np.unique(cells(v),return_inverse=True)
    nk=np.bincount(k)
    a=a-np.column_stack([np.bincount(k,w)/nk for w in a.T])[k]
    p=x.shape[1]
    beta,_,rank,_=np.linalg.lstsq(a[:,:p],a[:,p:],rcond=None)
    if rank!=p:
        raise ValueError('rank')
    return beta[0]


def solve(v,case,y,j,val):
    n,g=roots(val)
    if not np.isfinite(g):
        return n,g,g
    fun=lambda x:direct(v,case,y,x)[j]
    lo=max(G[0],g-.005)
    hi=min(G[-1],g+.005)
    a=brentq(fun,lo,hi,xtol=1.e-11)
    if abs(fun(a))>1.e-10 or abs(g-a)>.0004:
        raise ArithmeticError('root precision')
    return n,g,a



def measure(v,case,out):
    names=LABELS if case=='all' else LABELS[:2]
    y=v[names].values
    strata=cells(v)
    expected=direct(v,case,y,0.)
    full=[]
    bands=[[] for _ in names]
    for step in b.GRID if case=='all' else b.GRID[:1]:
        a=s.region(v.ra.values,*step)
        fits=[q.regression(design(v,g,case),y,strata,a) for g in G]
        val=np.array([h.value for h in fits])
        se=np.array([h.se for h in fits])
        loo=np.array([h.delete for h in fits])
        ids=fits[0].parent
        size=len(ids)
        base=dict(case=case,n=len(y),width=step[0],offset=step[1],regions=size)
        np.testing.assert_allclose(val[G==0.][0],expected,atol=1.e-10)
        items=[]
        for j,key in enumerate(names):
            ell=.0125 if case=='all' and j<2 else .025
            err=t.isf(ell,size-1)*se[:,j]
            z=val[:,j]
            sections=components(G,z-err,z+err)
            bands[j].extend(sections)
            if step==b.GRID[0]:
                full.append(solve(v,case,y,j,z))
            count,grid,root=full[j]
            deletions=np.array([roots(k)[1] for k in loo[:,:,j].T])
            items.append(deletions)
            meta=dict(**base,term=key)
            if case=='all' or step==b.GRID[0]:
                out['profile'].extend(dict(**meta,g=g,value=z[k],se=se[k,j],low=z[k]-err[k],
                    high=z[k]+err[k]) for k,g in enumerate(G))
            if case=='all':
                out['delete'].extend(dict(**meta,region=i,root=x) for i,x in zip(ids,deletions,strict=True))
            out['grid'].append(dict(**meta,solutions=count,linear=grid,root=root,
                jack=deletions.std()*np.sqrt(size-1.),missing=np.isnan(deletions).sum(),
                pieces=len(sections),low=min((k[0] for k in sections),default=np.nan),
                high=max((k[1] for k in sections),default=np.nan)))
        contrast=items[0]-items[1]
        out['difference'].append(dict(**base,delta=full[0][2]-full[1][2],
            jack=contrast.std()*np.sqrt(size-1.),missing=np.isnan(contrast).sum()))
    for j,key in enumerate(names):
        sections=combine(bands[j])
        meta=dict(case=case,n=len(y),term=key)
        for num,(x,z) in enumerate(sections):
            out['interval'].append(dict(**meta,piece=num,low=x,high=z,
                left=int(x<=G[0]+1.e-10),right=int(z>=G[-1]-1.e-10)))
        count,grid,root=full[j]
        sub=[z for z in out['grid'] if z['term']==key and z['case']==case]
        out['summary'].append(dict(**meta,raw=expected[j],solutions=count,root=root,linear=grid,
            jack=sub[0]['jack'],max_jack=np.max([z['jack'] for z in sub]),
            missing=sum(z['missing'] for z in sub),pieces=len(sections),
            low=sections[0][0] if sections else np.nan,high=sections[-1][1] if sections else np.nan))


def run():
    v=b.mask()
    z=triples(v)
    high=v.flux*np.exp(-v.alpha*d.RATIO)>=40.-1.e-9
    cases=dict(all=v,south=v[v.area=='south'],north=v[v.area=='north'],
           original=v[v.band=='original'],faint=v[v.band=='faint'],compact=v[v.both>0.],
           high843=v[high],uncapped=v,linear=v,triple=z,racs=z)
    out={k:[] for k in ['grid','profile','delete','difference','interval','summary']}
    for name,u in cases.items():
        measure(u,name,out)
        print(name,len(u),flush=True)
    for name,rows in out.items():
        write_csv(d.o.ROOT/'results'/('radio_act_inverse_'+name+'.csv'),pd.DataFrame(rows))
    print(pd.DataFrame(out['summary']).to_string(index=False))


if __name__=='__main__':
    run()
