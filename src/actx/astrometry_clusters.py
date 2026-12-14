"""Z45. Compare ACT cluster flags with independently recovered NILC hole positions."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import catalog,astrometry_pairs as p,registration_stats as stats
from .measure import sky_blocks

x=p.c.x


def nearest(ra,dec,centers):
    u,v=p.positions(ra,dec,shift=15.)
    tree=cKDTree(p.xyz(*centers))
    distance,idx=tree.query(p.xyz(u.ravel(),v.ravel()),workers=2)
    angle=2.*np.arcsin(distance/2.)/p.geo.ARCMIN
    np.testing.assert_allclose(angle,abs(p.geo.vector(u.ravel(),v.ravel(),
            centers[0][idx],centers[1][idx])),rtol=0.,atol=2.e-9)
    return angle.reshape(u.shape)


def summarize(dist,blocks,use,radius):
    hit=(dist[use]<=radius).astype(float)
    matched=hit[:,0]
    control=hit[:,1:].mean(axis=1)
    b,m,x=stats.counts(blocks[use],np.column_stack([matched,control,matched-control]))
    value,se,loo=stats.summarize(m,x)
    return dict(fields=len(hit),blocks=len(b),hits=matched.sum(),expected=control.sum(),
            rate=value[0],chance=value[1],excess=value[2],se=se[2],
            loo_min=loo[:,2].min(),loo_max=loo[:,2].max())


def run():
    x.pr.check_inputs(['act'])
    with catalog.table('act') as a:
        t=pd.DataFrame({k:a[k].astype(float) for k in ['RADeg','decDeg','redshift','fixed_SNR',
                       'flags','finderFlag','starFlag','dustFlag','ringFlag','extObjFlag']})
    if len(t)!=10040 or not np.isfinite(t.values).all():
        raise ValueError('catalog')
    f=t.finderFlag.values
    full=f>=0
    clean=t['flags'].values==0
    other=(f==0)&~clean
    if np.any(clean&(f!=0)) or np.sum(clean)!=8943 or (f>0).sum()!=469:
        raise ValueError('flag counts')
    groups=dict(all=full,clean=clean,other=other,finder=f>0,one=f==1,multiple=f>1)
    blocks=sky_blocks(t.RADeg.values,t.decDeg.values)
    all_rows=[]
    by_source=pd.DataFrame(dict(row=np.arange(len(t)),flags=t['flags'].astype(int),finder=f.astype(int)))
    sites=x.collect(read_only=True)
    for shift,label in [(0.,'native'),(.5,'both')]:
        ds={}
        for name,z in zip(x.NAMES,sites):
            s=z['private']>0
            ra,dec=x.coordinates(z['y'][s]+shift,z['x'][s]+shift)
            ds[name]=nearest(t.RADeg.values,t.decDeg.values,(ra,dec))
            by_source[name+'_'+label]=ds[name][:,0]
        ds['union']=np.minimum(ds['S'],ds['I'])
        for g,use in groups.items():
            for k,d in ds.items():
                for radius in [1.2,3.,5.]:
                    all_rows.append(dict(model=label,group=g,mask=k,radius=radius,
                             **summarize(d,blocks,use,radius)))
    q=pd.DataFrame(all_rows)
    print(q[(q['mask']=='S')&(q.model=='native')&q.group.isin(['clean','other','finder'])].to_string(index=False))
    p.write('clusters',q)
    p.write('cluster_sites',by_source)


if __name__=='__main__':
    run()
