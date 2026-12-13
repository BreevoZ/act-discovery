"""Z17. Common shape across proxy scales, spectral response, and ordinary stacks."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import velocity_shape_data as d,profile_ratio as pr
from .compact import write_csv
from .inference import holm
from .cmass_moments import GEO,merge_blocks

OUT=d.OUT
PAIR=['s12','s48']
MAIN=['s12_s48_B','s12_s48_BT','primary_mean_BT','primary_difference']
CHANNELS={'B':[0],'T':[1],'BT':[0,1]}
NULL={'B':[1.,0.],'T':[0.,1.],'difference':[1.,-1.]}


def group(z,part,width=6.,offset=0.):
    j=d.PARTS.index(part)
    b,ix=np.unique(merge_blocks(z['block'],width,offset),return_inverse=True)
    def merge(a):
        v=np.zeros((len(b),*a.shape[1:]),dtype=a.dtype)
        np.add.at(v,ix,a)
        return v
    if width==6.:
        np.testing.assert_array_equal(z['block'],b)
    return b,merge(z['n'][j]),merge(z['sums'][j,:,:,:2])


def cases(full):
    for x,y in [PAIR,['primary','mean']]:
        for channel in ('B','T','BT'):
            yield x+'_'+y+'_'+channel,x,y,channel
    if full:
        for x,y in combinations(d.PROXIES[2:],2):
            if [x,y]!=PAIR:
                yield x+'_'+y+'_B',x,y,'B'
        for x in d.PROXIES[2:]:
            yield x+'_mean_BT',x,'mean','BT'
    for x in d.PROXIES if full else ['primary']:
        for kind in NULL:
            yield x+'_'+kind,x,None,kind


def select(sums,x,y,kind):
    """Take the same galaxies for both rows and all retained apertures."""
    i=d.PROXIES.index(x)
    if y is None:
        return np.einsum('bcr,c->br',sums[:,i],np.array(NULL[kind]))[:,None]
    score=sums[:,[i,d.PROXIES.index(y)]]
    return score[:,:,CHANNELS[kind]].reshape(len(sums),2,-1)


def moments(n,sums):
    if len(n)!=len(sums) or sums.ndim!=3 or np.min(n)<=0 or not np.isfinite(sums).all():
        raise ValueError('data')
    value=sums.sum(axis=0)/n.sum()
    score=(sums-n[:,None,None]*value)/n.sum()
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=2.e-12)
    return value,score,pr.covariance(score)


def levels(z,tag,part,n,sums):
    k=d.PARTS.index(part)
    mean=z['mean'][k].sum(axis=0)/n.sum()
    rms=np.sqrt(z['gram'][k].sum(axis=0).diagonal()/n.sum())
    for j,proxy in enumerate(d.PROXIES):
        for kind in NULL:
            total=select(sums,proxy,None,kind)
            val,score,v=moments(n,total)
            e=np.sqrt(v.diagonal())
            deleted=val-score[:,0]/(1.-n[:,None]/n.sum())
            for a,r in enumerate(d.RADII):
                q=val[0,a]/e[a]
                yield dict(tag=tag,part=part,proxy=proxy,field=kind,radius=r,
                           n=n.sum(),regions=len(n),weight_mean=mean[j],weight_rms=rms[j],
                           value=val[0,a],se=e[a],t=q,p=2.*student.sf(abs(q),len(n)-1),
                           delete_min=deleted[:,a].min(),delete_max=deleted[:,a].max())


def evaluate(tag,z,out):
    for part in d.PARTS:
        for width,offset in GEO:
            b,n,sums=group(z,part,width,offset)
            if width==6.:
                out['profiles'].extend(levels(z,tag,part,n,sums))
            for name,x,y,kind in cases(width==6.):
                if width>6. and name not in MAIN:
                    continue
                raw=select(sums,x,y,kind)
                v,g,c=moments(n,raw)
                key=dict(tag=tag,part=part,width=width,offset=offset,test=name)
                row=dict(**key,n=n.sum(),max_share=n.max()/n.sum(),dimension=v.shape[1],
                         regions=len(n),available=len(n)>v.size,primary=False)
                if row['available']:
                    if y is None:
                        row.update(pr.zero(v[0],c,len(n)))
                    else:
                        a=pr.Profile(v,c)
                        item,arcs=a.test(len(n))
                        row.update(item)
                        for j,(l,h) in enumerate(arcs):
                            out['gain'].append(dict(**key,piece=j,angle_low=np.rad2deg(l),
                                angle_high=np.rad2deg(h),low=pr.ratio(l),high=pr.ratio(h)))
                        if width==6. and name in MAIN:
                            phi=np.linspace(-np.pi/2,np.pi/2,361)
                            for r,q in zip(phi,a.distance(phi)):
                                out['scan'].append(dict(**key,angle=np.rad2deg(r),q=q,
                                    cut=item['cut'],p=pr.tail(q,a.dim,len(n))))
                out['geography'].append(row)


def report(out):
    a=pd.DataFrame(out['geography'])
    ix=(a.tag=='lrg')&(a.part=='all')&(a.width==6.)&a.test.isin(MAIN)
    if ix.sum()!=len(MAIN) or not a.loc[ix,'available'].all():
        raise ValueError('missing primary')
    a.loc[ix,'primary']=True
    a.loc[ix,'adjusted']=holm(a.loc[ix,'p'].to_numpy())
    print(a.loc[ix,['test','q','dimension','gain','p','adjusted']].to_string(index=False))
    out['geography']=a
    out['values']=a[a.width==6.]
    for key,values in out.items():
        write_csv(OUT/f'velocity_shape_{key}.csv',pd.DataFrame(values))


def run():
    if d.MAPS[:2]!=['B','tsznull']:
        raise ValueError('channel order')
    out={k:[] for k in ['geography','profiles','gain','scan']}
    for tag in d.TAGS:
        evaluate(tag,d.load(tag),out)
    report(out)


if __name__=='__main__':
    run()
