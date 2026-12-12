"""W3d. Repeat using homogeneous survey components and stronger joint angular coverage."""
from time import monotonic
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.sparse import csr_array
from .edge_classes import SCALES,CHANNELS,FILTERS,solve,decorate
from .edge_accumulate import inputs,native
from .ucenter_data import setup
from .ucenter_kernel import responses
from .tracer_pair import reweight,FOLDER,SETS,optical,atomic,OUT
from .conditional_counts import angular
from .edge_class_stats import selected,describe
from .edge_estimate import fields,estimate
from .conditional_analysis import covariance


def coverage(a,c):
    v=[angular(a,d,np.ones((len(d),1)),angles=np.array([8.,30.]),
               cuts=np.array([.01]))[:,1,:,:,0].sum(axis=(1,2)) for d in c]
    return np.minimum(*v)


def cases(tag,c):
    for x in c:
        x['both']=coverage(x,c)
    for k in (10.,25.):
        yield 'k'+str(int(k)),[v.both.values>=k for v in c]
    if tag=='eboss':
        yes=np.ones(len(c[1]),bool)
        yield 'footprint',[c[0].simple.values==0,yes]
        yield 'new_red',[c[0].kind.values==0,yes]
        yield 'cmass',[c[0].kind.values>0,yes]
        yield 'foot_both',[(c[0].simple.values==0)&(c[0].both.values>=10.),c[1].both.values>=10.]
    else:
        yield 'deep',[v.deep.values for v in c]
        yield 'shallow',[~v.deep.values for v in c]


def one(g,z0,alpha):
    sky=[]
    for d in g:
        X=[]
        for key in ('balanced','raw'):
            x,use,_,_=responses(d.z.values,d[key].values,z0)
            if not np.all(use[alpha>0.]):
                return None
            X.append(x)
        # Only the angular edge sums are needed. A zero sparse row disables aperture products.
        sky.append(inputs(csr_array((1,len(d))),d,*X))
    return np.stack([solve(sky[i],None if i==j else sky[j],alpha) for i,j in CHANNELS],axis=1)


def sweep(c,cut,tag,z0,alpha,blocks):
    catalog=[v.loc[k].copy().reset_index(drop=True) for v,k in zip(c,cut)]
    lo,hi=SETS[tag][2:]
    grid=np.arange(round(100*lo),round(100*hi)+1,2)/100.
    _,w,_=reweight(catalog,grid,z0)
    _,r,_=reweight([v.assign(w=1.) for v in catalog],grid,z0)
    for d,x,y in zip(catalog,w,r):
        d['balanced'],d['raw']=x[:,0],y[:,0]
    idx=[d.groupby('region').indices for d in catalog]
    count=np.array([[len(i.get(k,[])) for i in idx] for k in blocks])
    keep=count.min(axis=1)>=500
    vals=np.full((len(blocks),len(SCALES),len(CHANNELS),2),np.nan)
    def work(i):
        g=[d.iloc[t[blocks[i]]] for d,t in zip(catalog,idx)]
        return one(g,z0,alpha[i])
    with ThreadPoolExecutor(max_workers=5) as pool:
        valid=np.flatnonzero(keep)
        for j,y in zip(valid,pool.map(work,valid)):
            if y is not None:
                vals[j]=y
    return vals,count


def run(a,tag):
    start=monotonic()
    native()
    q,c,z0=setup(a,tag,decorate=decorate)
    f=fields(tag)
    k=coverage(q,c)>=10
    h=np.zeros((len(f['n']),len(z0)))
    np.add.at(h,(np.searchsorted(f['block'],q.region.values[k]),q.anchor.values[k]),1.)
    # The parent W3b2/W3c selection also drops anchors with no possible A or R.
    keys=[t.groupby('region').indices for t in c]
    for i,block in enumerate(f['block']):
        for t,key in zip(c,keys):
            b=t.iloc[key[block]]
            valid=responses(b.z.values,b.balanced.values,z0)[1]
            h[i,~valid]=0.
    np.testing.assert_equal(h.sum(axis=1),f['n'])
    alpha=h/f['n'][:,None]
    base=np.stack([np.stack([estimate(f,'main',g,j)[0] for g in FILTERS.T],axis=1)
                   for j in range(2)],axis=-1)
    rows=[]
    vals=[]
    for label,cut in cases(tag,c):
        v,count=sweep(c,cut,tag,z0,alpha,f['block'])
        ok=np.isfinite(v).all(axis=(1,2,3))
        vals.append((label,v,count))
        print(tag,label,ok.sum(),round(monotonic()-start,2),flush=True)
        for j,key in enumerate(['main','raw']):
            common=dict(survey=tag,case=label,weight=key,red=count[ok,0].sum(),elg=count[ok,1].sum(),
                        support=ok.sum(),removed=(~ok).sum())
            if ok.sum()<12:
                rows.append(dict(**common,status='insufficient'))
                continue
            n=f['n'][ok]
            u=v[ok,...,j]
            b=base[ok,...,j]
            out=describe(u[:,0],n)
            try:
                r,d=selected(u,n,tag)
                p,h0=selected(b,n,tag)
            except ValueError:
                rows.append(dict(**common,**out,status='nonpositive'))
                continue
            rows.append(dict(**common,**out,**r,status='ok',original=p['gap'],original_se=p['se'],
                             change=r['gap']-p['gap'],change_se=np.sqrt(covariance(d-h0))))
    atomic(FOLDER/f'pairgraph_restrict_{tag}.npz',block=f['block'],n=f['n'],scales=SCALES,
           labels=[t[0] for t in vals],values=np.stack([t[1] for t in vals]),count=np.stack([t[2] for t in vals]))
    return rows


if __name__=='__main__':
    a=optical()
    rows=[r for tag in SETS for r in run(a,tag)]
    f=pd.DataFrame(rows)
    f.to_csv(OUT/'pairgraph_restrictions.csv',index=False,float_format='%.12g')
    print(f[f.weight=='main'][['survey','case','support','status','rho','first','second','gap','se','change',
                              'change_se']].round(4).to_string(index=False))
