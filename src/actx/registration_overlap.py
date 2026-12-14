"""Pair inpainting components to the independent list of required subtraction sites."""
import numpy as np
import pandas as pd
from . import registration_transfer as h,astrometry_stats as m

r,p=h.r,h.p
c=p.c


def dx(x,u):
    return (x-u+c.NX//2)%c.NX-c.NX//2


def catalog():
    s,i=c.x.collect(read_only=True)
    y,x,name=c.classify(i)
    use=(name=='single')&(i['inside']==i['count'])
    where=np.flatnonzero(use)
    a,d=c.x.coordinates(y[use],x[use])
    _,_,west=c.region(a,d)
    sites=np.flatnonzero(s['private']>0)
    xy=p.xyz(*c.x.coordinates(s['y'][sites],s['x'][sites]))
    dist,k=p.cKDTree(xy).query(p.xyz(a,d),k=2)
    near=sites[k[:,0]]
    cc=s['component'][near]
    sy,sx,kind=c.classify(s)
    arc=120.*np.arcsin(dist/2.)/p.geo.ARCMIN
    delta=dx(s['x'][near],x[use])
    by=s['y'][near]-y[use]
    exact=(delta==0)&(by==0)
    np.testing.assert_array_equal(arc[:,0]<1.e-5,exact)
    possible=arc[:,0]<=120.
    if np.unique(near[possible]).size!=possible.sum():
        raise ValueError('repeated nearest required site')
    simple=(possible&np.isin(kind[cc],c.AXES)&(s['count'][cc]==s['inside'][cc]))
    if np.unique(cc[simple]).size!=simple.sum():
        raise ValueError('multiple simple components')
    return pd.DataFrame(dict(component=where,west=west.astype(int),site=near,
       s_component=cc,s_group=kind[cc],nearest=arc[:,0],second=arc[:,1],exact=exact.astype(int),
       simple=simple.astype(int),x=delta,y=by,midx=dx(sx[cc],x[use]),midy=sy[cc]-y[use],
       tied=(np.abs(arc[:,0]-arc[:,1])<1.e-7).astype(int)))


def samples(t):
    good=t.nearest.values<=120.
    exact=t.exact.values>0
    easy=t.simple.values>0
    identical=exact&(t.s_group.values=='single')&easy
    return dict(all=np.ones(len(t),bool),same_site=exact,different=~exact,
                same_simple=identical,other=~identical,close=good,simple=easy,
                single=easy&(t.s_group.values=='single'),double=easy&(t.s_group.values!='single'))


def geometry(tab):
    rows=[]
    for label,select in [('all',tab.west>=0),('west',tab.west>0),('east_or_edge',tab.west==0)]:
        t=tab[select]
        for group,ok in samples(t).items():
            q=t[ok]
            rows.append(dict(area=label,group=group,fields=len(q),same=q.exact.sum(),
               adjacent=((q.x.abs()+q.y.abs())==1.).sum(),
               diagonal=((q.x.abs()==1.)&(q.y.abs()==1.)).sum(),
               within_120=(q.nearest<=120.).sum(),second_120=(q.second<=120.).sum(),
               ties=q.tied.sum(),simple=q.simple.sum(),
               mid_dx=q.midx.mean()*30. if group in ['simple','single','double'] else np.nan,
               mid_dy=q.midy.mean()*30. if group in ['simple','single','double'] else np.nan))
    return rows


def paired(tab):
    t,_=p.sample()
    where=(t['mask'].values=='I')&(t.group.values=='single')
    q=tab[tab.west>0]
    np.testing.assert_array_equal(t.component.values[where],q.component.values)
    z=p.data(t)
    models,_,ok=h.apply(t,z,h.read())
    if not ok[where].all():
        raise ValueError('coordinate support')
    change=(models[:,2,0]-models[:,1,0])[where]
    offsets=m.moments(r.project(t,z,'both'),len(t))[where]
    blocks=m.sky_blocks(t.ra.values[where],t.dec.values[where])
    rows=[]
    for group,k in samples(q).items():
        b,n,a=h.s.counts(blocks[k],np.column_stack([change[k],offsets[k]]))
        delta,se,loo=h.s.summarize(n,a[:,:1])
        total=a[:,1:].sum(axis=0)
        avg=m.scale(total)
        err=m.jack(avg,m.scale(total-a[:,1:]))
        rows.append(dict(group=group,fields=k.sum(),blocks=len(b),gain=delta[0],se=se[0],
                   min_gain=loo.min(),max_gain=loo.max(),excess=avg[3],w=avg[5],
                   w_se=err[5],n=avg[6],n_se=err[6]))
    return rows


def run():
    t=catalog()
    p.write('overlap',t)
    p.write('overlap_detail',pd.DataFrame(geometry(t)))
    a=pd.DataFrame(paired(t))
    print(a.to_string(index=False))
    p.write('overlap_transfer',a)


if __name__=='__main__':
    run()
