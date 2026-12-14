"""Z42b. Paired coverage resampling across displaced and native eligibility rules."""
import numpy as np
from . import detector_stats as a

b,s=a.b,a.s
SEED=57432
DRAWS=4999
DIFF=[('B','A'),('C','A'),('CB','B'),('CB','C'),('D','CB'),('D','A'),('D','C')]
MAP=np.stack(list(a.OFFSETS.values()))


def totals(data,meta):
    raw=b.make(data,meta)[:,:,:,0,:]
    return data['q'],data['h'],b.sum_by(raw,meta['cell'],len(data['block']))


def fit(summary,w):
    q,h,raw=summary
    def mix(z):
        return (w@z.reshape(len(z),-1)).reshape((len(w),)+z.shape[1:])
    Z=mix(q)
    if Z.min()<=0:
        raise ValueError('empty exposure')
    H=mix(h)@b.d.t.al.TRACE
    A=(H[:,:,0]-H[:,:,1])/Z[:,:,None]
    l,real,rnd=b.vectors(mix(raw))
    t=real+rnd
    y=(t[:,:,0]-t[:,:,1]-np.einsum('nbi,nbiu->nbu',A,l))/Z[:,:,None]
    return np.einsum('db,nbi,ki->ndk',b.m.DESIGN,y,MAP,optimize=True)


def compare(data,field,all_blocks,weights):
    meta=b.info(data,field)
    summary=totals(data,meta)
    use=np.searchsorted(all_blocks,data['block'])
    np.testing.assert_array_equal(all_blocks[use],data['block'])
    term,score=b.summary(data,meta)
    val=term[:,:,0].sum(axis=0)@MAP.T
    u=np.zeros((len(all_blocks),)+val.shape)
    u[use]=score[:,:,0]@MAP.T
    np.testing.assert_allclose(fit(summary,np.ones((1,len(use))))[0],val,atol=1.e-12)
    boot=fit(summary,weights[:,use])
    return val,u,boot,a.survey(data,meta),use


def collect(z,prior,area,out):
    cases={key:b.cells(z,prior,area,key) for key in b.FOOTPRINT}
    blocks=cases['D']['block']
    rng=np.random.default_rng([SEED,b.AREAS.index(area)])
    n=len(blocks)
    weights=rng.multinomial(n,np.full(n,1./n),size=DRAWS)
    for field in b.FIELDS:
        results={}
        for key,data in cases.items():
            ident=dict(area=area,field=field,foot=key)
            val,u,boot,stats,use=compare(data,field,blocks,weights)
            out['geometry'].append(dict(**ident,**stats))
            results[key]=val,u,boot,use
            err=s.scale(u[use])
            for i,name in enumerate(a.D):
                for j,tag in enumerate(a.OFFSETS):
                    out['footprint'].append(dict(**ident,design=name,tag=tag,
                        groups=len(use),value=val[i,j],se=err[i,j],boot=boot[:,i,j].std(ddof=1)))
        for left,right in DIFF:
            y,u,t,ids=results[left]
            x,v,r,jds=results[right]
            select=np.union1d(ids,jds)
            err=s.scale((u-v)[select])
            delta=t-r
            low,high=np.quantile(delta,[.025,.975],axis=0)
            for i,name in enumerate(a.D):
                for j,tag in enumerate(a.OFFSETS):
                    if tag not in ['even4','-4','4','even2','even6','0']:
                        continue
                    out['paired'].append(dict(area=area,field=field,left=left,right=right,
                        design=name,tag=tag,groups=len(select),draws=DRAWS,seed=SEED,
                        value=y[i,j]-x[i,j],se=err[i,j],boot=delta[:,i,j].std(ddof=1),
                        low=low[i,j],high=high[i,j]))


def run():
    z,prior=b.d.collect(read_only=True)
    out=dict(geometry=[],footprint=[],paired=[])
    for area in ['west','full']:
        collect(z,prior,area,out)
    a.finish(out)
    for row in out['footprint']:
        if row['field']=='clean' and row['tag']=='even4' and row['design']=='local':
            print(row)


if __name__=='__main__':
    run()
