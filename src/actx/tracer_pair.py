"""W3a. Match LRG and ELG spectra in the exact partition induced by all redshift windows."""
from time import monotonic
import numpy as np
import pandas as pd
from .conditional_data import spectra,cells,OUT,FOLDER
from .conditional_counts import angular,cell_cdf,atomic,optical
from .conditional_margin import anchors
from .conditional_unique import Earlier

SETS={'desi':('lrg','elg',.8,1.1),'eboss':('dr16lrg','dr16elg',.6,1.)}
ANGLES=np.array([3.,8.,15.,30.,60.])
CUTS=np.array([.01,.05,.065])
ALT={'clip':np.array([.015,.05,.065]),'short':np.array([.01,.035,.065]),
     'long':np.array([.01,.065,.08])}
COLORS=['red','elg']


def domain(a,tag,minimum=500):
    x,y,lo,hi=SETS[tag]
    both=[]
    for t in (x,y):
        d=spectra(t)
        e=d[(d.z>lo)&(d.z<hi)].reset_index(drop=True)
        both.append(e.assign(region=cells(e)))
    def support(d):
        r,n=np.unique(d.region.values,return_counts=True)
        return r[n>=minimum]
    regions=np.intersect1d(*map(support,both))
    g=cells(a)
    keep=a.z.between(round(lo+.02,6),round(hi-.02,6)).values&np.isin(g,regions)
    q=a[keep].assign(region=g[keep]).reset_index(drop=True)
    c=[d[d.region.isin(regions)].reset_index(drop=True) for d in both]
    grid=np.arange(round(100*lo),round(100*hi)+1,2)
    z0=(grid[1:-1]+1)/100.
    assert np.isin(anchors(q.z.values),z0).all()
    return q,c,grid/100.,z0


def partition(grid,z0,cuts=CUTS):
    """Half-open redshift bins. A negative-side equality is assigned to larger |u|."""
    z=z0[:,None]
    step=(1.+z)*cuts
    e=np.unique(np.r_[grid,(z+step).ravel(),np.nextafter(z-step,np.inf).ravel()])
    return e[(e>grid.min())&(e<grid.max())]


def indices(c,edges):
    k=np.unique(np.concatenate([t.region.values for t in c]))
    m=len(edges)+1
    return [np.searchsorted(k,d.region.values)*m+np.searchsorted(edges,d.z.values,side='right')
            for d in c],len(k)*m


def equalize(inds,m,wt):
    if len(wt)!=2 or len(inds)!=2:
        raise ValueError('Need two tracers')
    n=np.array([np.bincount(j,weights=w,minlength=m) for j,w in zip(inds,wt)])
    s=n.sum(axis=0)
    if not (np.isfinite(n).all() and n.min()>=0.):
        raise ValueError('Invalid input weights')
    scale=np.divide(2*n[::-1],s,out=np.zeros_like(n),where=s>0.)
    y=[w*coeff[j] for j,w,coeff in zip(inds,wt,scale)]
    n0,n1=[np.bincount(j,weights=w,minlength=m) for j,w in zip(inds,y)]
    np.testing.assert_allclose(n0,n1,atol=1.e-10,rtol=2.e-13)
    return y,n


def reweight(c,grid,z0,cuts=CUTS,tag=None,sensitivity=False):
    edges=partition(grid,z0,cuts)
    inds,m=indices(c,edges)
    w=[d.w.values for d in c]
    weights={'balanced':w}
    if sensitivity:
        earlier=Earlier()
        earlier.add('red',c[0])
        ok,_=earlier.match(c[1])
        weights.update(raw=[np.ones(len(d)) for d in c],unique=[w[0],w[1]*ok])
        if tag=='desi':
            weights['deep']=[d.w.values*d.deep.values for d in c]
        weights['native']=w
    rows=[]
    values=[[],[]]
    for name,b in weights.items():
        v,n=equalize(inds,m,b)
        if name=='native':
            v=b
        for j,x in enumerate(v):
            count=np.bincount(inds[j][x>0.],minlength=m)
            rows.append(dict(weight=name,color=COLORS[j],n=len(x),eligible=(b[j]>0.).sum(),
                 kept=(x>0.).sum(),weight_sum=x.sum(),ess=x.sum()**2/(x@x),maxweight=x.max(),
                 occupied=(n[j]>0.).sum(),shared=(n.min(axis=0)>0.).sum(),
                 fraction_of_mass=x[count[inds[j]]<=2].sum()/x.sum(),edges=len(edges)))
            values[j].append(x)
    return list(weights),[np.column_stack(x) for x in values],rows


def count(q,c,W,cuts=CUTS,angles=ANGLES):
    """Outputs have axes [target, ring, A/R, color, weight] and [target, A/R, color, weight]."""
    v=q.assign(z=anchors(q.z.values))
    idx,key=np.unique(np.array([v.z.values,v.region.values]).T,axis=0,return_inverse=True)
    rep=pd.DataFrame(dict(z=idx[:,0],region=idx[:,1].astype(int)))
    local=[]
    whole=[]
    for d,w in zip(c,W):
        x=angular(v,d,w,angles=angles,cuts=cuts).sum(axis=3)
        b=cell_cdf(rep,d,w,cuts).sum(axis=2)
        local.append(x[:,:,[1,3],:])
        whole.append(b[:,[1,3],:][key])
    return np.stack(local,axis=3),np.stack(whole,axis=2)


def validate(b):
    # Check the whole-cell totals independently of the binning machinery in equalize.
    scale=np.maximum(1.,b.max(initial=0.))
    gap=np.abs(b[:,:,0]-b[:,:,1]).max(initial=0.)
    if gap>scale*1.e-11:
        raise ValueError('Cell totals disagree')
    return gap


def path(tag,label):
    return FOLDER/f'tracer_{tag}_{label}.npz'


def load(a,tag,label='base',weight='balanced'):
    with np.load(path(tag,label)) as f:
        j=list(f['names']).index(weight)
        idx=pd.Index(a.id).get_indexer(f['ids'])
        assert (idx>=0).all()
        q=a.iloc[idx].reset_index(drop=True)
        q=q.assign(region=cells(q))
        np.testing.assert_equal(f['region'],q.region.values)
        np.testing.assert_equal(f['z0'],anchors(q.z.values))
        np.testing.assert_equal(f['angles'],ANGLES)
        np.testing.assert_equal(f['cuts'],CUTS if label=='base' else ALT[label])
        return q,f['x'][...,j].copy(),f['b'][...,j].copy()


def measure(a,tag):
    start=monotonic()
    q,c,grid,z0=domain(a,tag)
    print(tag,len(q),q.region.nunique(),[len(d) for d in c],flush=True)
    records=[]
    for label,cuts in dict(base=CUTS,**ALT).items():
        names,W,rows=reweight(c,grid,z0,cuts,tag,label=='base')
        x,b=count(q,c,W,cuts)
        for j,name in enumerate(names):
            gap=validate(b[...,j]) if name!='native' else np.nan
            for r in rows:
                if r['weight']==name:
                    r.update(survey=tag,window=label,targets=len(q),regions=q.region.nunique(),max_cell_gap=gap)
        records.extend(rows)
        atomic(path(tag,label),ids=q.id.values,region=q.region.values,z0=anchors(q.z.values),
               angles=ANGLES,cuts=cuts,names=names,x=x,b=b)
        print(tag,label,np.round(monotonic()-start,2),flush=True)
    return records


if __name__=='__main__':
    a=optical()
    tab=pd.DataFrame(row for tag in SETS for row in measure(a,tag))
    tab.to_csv(OUT/'tracer_balance.csv',index=False,float_format='%.12g')
