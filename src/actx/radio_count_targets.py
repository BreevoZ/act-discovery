"""Z64b. Conditional count approximations evaluated on clustered LRG targets."""
import numpy as np
import pandas as pd
from . import radio_count as r,radio_cluster as c

a,d,g,rs=r.a,r.d,r.g,r.rs
LABELS=r.REGIONS+['interaction']


def targets(t):
    """Three full-veto departures and the failure of union additivity."""
    n=t[...,0,0]
    mean=t[...,0,1]/n
    first=-t[...,1,1]/n+mean*t[...,1,0]/n
    delta=t[...,2,1]/t[...,2,0]-mean
    interaction=delta[...,2]-delta[...,0]-delta[...,1]
    return np.concatenate([delta-first,interaction[...,None]],axis=-1)


def inference(cell,stats,scale=(6,0),reps=g.m.REPS,signs=g.m.SIGNS):
    b=g.r.region(cell,*scale)
    _,_,t=rs.counts(b,stats[:,:,[0,1,5],:2])
    n=len(t)
    mass=t[:,0,0,0]
    whole=t.sum(axis=0)
    best=targets(whole)
    loo=targets(whole-t)
    err=np.sqrt(n-1.)*loo.std(axis=0)
    score=targets(whole+1.e-20j*t).imag*1.e20
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-10)
    rng=np.random.default_rng(rs.SEED)
    draws=[]
    for i in range(0,reps,1200):
        x=rng.multinomial(n,np.full(n,1./n),size=min(reps-i,1200))
        sums=(x@t.reshape(n,-1)).reshape((-1,)+t.shape[1:])
        if np.any(sums[...,2,0]<=0.):
            raise ValueError('no survivors')
        draws.append(targets(sums))
    ci=np.percentile(np.concatenate(draws),[.5,2.5,97.5,99.5],axis=0)
    rng=np.random.default_rng(rs.SEED+1)
    hits=np.zeros(len(LABELS),int)
    for i in range(0,signs,2000):
        z=rng.integers(0,2,size=(min(signs-i,2000),n),dtype=np.int8)
        hits+=(abs((2.*z-1.)@score)>=abs(best)-1.e-12*abs(score).sum(axis=0)).sum(axis=0)
    p=(1.+hits)/(1.+signs)
    adjusted=rs.holm(p)
    return [dict(width=scale[0],offset=scale[1],region=label,blocks=n,
                   anchors=mass.sum(),largest=mass.max()/mass.sum(),value=best[j],
                   se=err[j],lo_delete=loo[:,j].min(),hi_delete=loo[:,j].max(),
                   reps=reps,lo99=ci[0,j],lo95=ci[1,j],hi95=ci[2,j],hi99=ci[3,j],
                   signs=signs,p=p[j],holm=adjusted[j]) for j,label in enumerate(LABELS)]


def metrics(t):
    v=r.adjusted(t)
    terms=r.response(t)[1.]
    v.update({k:terms[k] for k in ['term2','res2','res3','normalization','excess']})
    return v


def profile(values,n,base,kind):
    rows=[]
    for term,y in values.items():
        mu=y[0]
        loo=y[1:]
        se=np.sqrt(n-1.)*loo.std(axis=0)
        for j,region in enumerate(LABELS):
            for k,name in enumerate(d.MAPS):
                if k and (base['sample']!='inside' or base['radius']!=2.1):
                    continue
                rows.append(dict(**base,kind=kind,blocks=n,region=region,term=term,map=name,
                       value=mu[j,k],se=se[j,k],low=loo[:,j,k].min(),high=loo[:,j,k].max()))
    return rows


def pool(stats,base):
    t=stats.sum(axis=0)
    with_loo=np.concatenate([t[None],t-stats])
    y=metrics(with_loo)
    values={k:r.components(v) for k,v in y.items()}
    return profile(values,len(stats),dict(**base,anchors=t[0,0,0]),'pooled')


def local(stats,base):
    mass=stats[:,0,0,0]
    mean,var,p0,p1,p2=r.occupancy(stats)
    good=(mass>=200)&((var>0.)&(p0>0.)&(p1>0.)).all(axis=1)
    if good.sum()<3:
        return []
    w=mass[good]
    values={}
    for k,v in metrics(stats[good]).items():
        mu,_,loo=rs.summarize(w,r.components(v)*w[:,None,None])
        values[k]=np.concatenate([mu[None],loo])
    return profile(values,len(w),dict(**base,anchors=w.sum()),'local')

def direct(y,counts,stats,base):
    rows=[]
    for i,label in enumerate(r.REGIONS):
        n=counts[:,i]
        for j,key in enumerate(['empty','one','two']):
            subset=n==j
            rec=stats[i,a.MOM.index(key)]
            np.testing.assert_equal(rec[0],subset.sum())
            np.testing.assert_allclose(rec[1:],y[subset].sum(axis=0),atol=1.e-9,rtol=1.e-10)
            if not subset.any():
                continue
            rows.append(dict(**base,region=label,count=j,anchors=len(n),positions=subset.sum(),
                        mean_n=n.mean(),variance=n.var(),y=y[subset,0].mean(),
                        T=y[subset,1].mean()))
        direct=y[n==0].mean(axis=0)-y.mean(axis=0)
        np.testing.assert_allclose(direct,r.response(stats)[1.]['delta'][i],atol=1.e-10)
    return rows


def populations(q,s):
    inside=s['cluster_mas']<=600000
    core=s['cluster_mas']<=126000
    cluster=c.clusters()[1]
    points=c.Catalog(q.ra.values[inside],q.dec.values[inside],q.z.values[inside])
    cl=c.nearest(points,cluster)
    np.testing.assert_equal(s['cluster_mas'][inside],np.ceil(cl.sep*60000.))
    block=rs.sky_blocks(q.ra.values,q.dec.values)
    block[inside]=rs.sky_blocks(cluster.ra[cl.row],cluster.dec[cl.row])
    no=s['central_flux']==0.
    return block,{'inside':inside,'outside':~inside,'all':np.ones(len(q),bool),
           'core':core,'annulus':inside&~core,'near':s['speed']<=1500.,'projected':s['speed']>=5000.,
           'no_mutual':no,'inside_no_mutual':inside&no}


def run():
    q,s,z,info=g.inputs()
    block,groups=populations(q,s)
    out={k:[] for k in ['galaxy','state','peak_test','peak_coarse','peak_block']}
    for j,radius in enumerate(d.RADII):
        y=g.maps(z,j)
        counts=a.h.regions(info['number'],j)
        for label,use in groups.items():
            if j!=d.MAIN and label not in ['inside','outside']:
                continue
            cell,x=a.design(block[use])
            v=a.moments(x,y[use],counts[use])
            base=dict(sample=label,radius=radius)
            out['galaxy'].extend(pool(v,base))
            out['galaxy'].extend(local(v,base))
            out['state'].extend(direct(y[use,:,0]-y[use,:,1],counts[use],v.sum(axis=0),base))
            if label=='inside' and j==d.MAIN:
                out['peak_test']=inference(cell,v)
                print(pd.DataFrame(out['peak_test']).to_string(index=False),flush=True)
                out['peak_coarse']=[row for z0 in c.COARSE for row in inference(cell,v,z0)]
                for k,b0 in enumerate(cell):
                    for i,name in enumerate(r.REGIONS):
                        out['peak_block'].append(dict(cell=b0,region=name,n=v[k,i,0,0],
                            y=v[k,i,0,1],count=v[k,i,1,0],product=v[k,i,1,1],
                            clear=v[k,i,5,0],retained=v[k,i,5,1]))
    for k,rows in out.items():
        r.write(k,rows)


if __name__=='__main__':
    run()
