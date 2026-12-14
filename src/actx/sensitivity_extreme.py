"""Z37b. Stress the inverse up to the first sky-augmented moment singularity."""
from dataclasses import replace
import numpy as np
from scipy.optimize import brentq
from . import sensitivity_fit as h

s,a,p,f=h.s,h.a,h.poly,h.f
TOL_T=2.e-10
TOL_Y=2.e-10
NSTEP=16000


def earliest(r,target,stop,tol=TOL_T):
    """Bound the first possible crossing starting below target, retaining ambiguous branches."""
    start=r.value(0.)
    if target<=start:
        raise ValueError('requires positive initial gap')
    pending=[(0.,stop,start,r.value(stop))]
    cells=0
    while pending:
        l,b,v,w=pending.pop()
        cells+=1
        lower,upper=r.bounds(l,b,v,w)
        if upper<target:
            continue
        if b-l<=tol or cells>=NSTEP:
            if w>=target and v<=target:
                root=brentq(lambda x:r.value(x)-target,l,b,xtol=2.e-14)
                return dict(status='cross',root=root,left=l,right=b,regions=cells)
            return dict(status='unresolved',root=-1.,left=l,right=b,regions=cells)
        mid=.5*(l+b)
        val=r.value(mid)
        pending.extend([(mid,b,val,w),(l,mid,v,val)])
    return dict(status='below',root=-1.,left=stop,right=stop,regions=cells)


def metrics(j,x,field,expect):
    """Evaluate remote fits on both corrected and observed held-out moments."""
    q=j.problem
    adj=replace(q,gram=q.gram-x*j.shot)
    sol=f.fit(adj)
    ev=np.linalg.eigvalsh(sol.scaled)
    b=sol.beta[:,:,field]
    same=(j.raw-j.cov.sum(axis=1))[:,0].sum(axis=1)
    term=((q.kernel[:,0]-x*same)*b).sum(axis=1)
    pred=term.sum()
    err=abs(pred-expect)
    np.testing.assert_allclose(pred,expect,atol=3.e-10,rtol=2.e-8)
    rhs=q.xy[:,:,field]
    power=q.power[:,field].sum()
    def gain(g):
        model=np.einsum('gij,gj->gi',g,b)
        return ((2.*rhs-model)*b).sum()/power
    peak=abs(term).max()
    gr=np.bincount(sol.index,weights=term)
    size=np.linalg.norm(b,axis=1)
    return dict(pred=pred,error=err,min_d=ev.min(),condition=(ev[:,-1]/ev[:,0]).max(),
               gain=gain(adj.gram),observed_gain=gain(q.gram),max_cell=peak,
               max_set=abs(gr).max(),absolute=abs(term).sum(),sum_squares=(term**2).sum(),
               norm_median=np.median(size),norm_max=size.max(),
               parent_median=(1.-x)*np.median(size),parent_max=(1.-x)*size.max())


def evaluate(obj,name):
    w=np.ones(len(obj.problem.block))
    obs,power,args=h.moments(obj,w)
    first,delta,eigs=p.coefficients(*args,verify=True)
    limit=h.with_sky(args,power)
    maximum=eigs.max()
    for j,field in enumerate(s.PRIMARY):
        r=p.Track(first[0,j],delta[0,j],eigs)
        goal=obs[0,j]
        stop=min(.999999999,limit[j])
        if 1.-stop*maximum<=p.FLOOR:
            raise ArithmeticError('no resolvable gap to the singularity')
        root=earliest(r,goal,stop)
        envelope=r.range(stop,tol=TOL_Y)
        np.testing.assert_equal(root['status']=='below',envelope['upper']<goal)
        meta=dict(model=name,field=field,goal=goal)
        yield 'edge',dict(**meta,**root,**envelope,limit=stop,prob=1.-stop,
              floor=1.-stop*maximum,max_amplification=1./(1.-stop*maximum))
        points=[('initial',0.),('main',.5),('extended',.9/maximum),('stress',.99/maximum),
                ('end',stop),('maximum',envelope['argmax'])]
        if root['status']=='cross':
            points.append(('cross',root['root']))
        for tag,x in points:
            info=metrics(obj,x,j,r.value(x))
            yield 'extreme',dict(**meta,tag=tag,t=x,p=1.-x,floor=1.-x*maximum,**info)
        # Logarithmic spacing in relative eigenvalue, including the singular edge of the sky Gram.
        for x in (1.-np.geomspace(1.,1.-stop*maximum,181))/maximum:
            yield 'path',dict(**meta,t=x,p=1.-x,amplification=1./(1.-x*maximum),pred=r.value(x))


def run():
    ref,z=h.t.m.collect()
    rows={'edge':[],'extreme':[],'path':[]}
    for name in h.MODELS:
        obj=h.observed(ref,z,name,True)
        for key,v in evaluate(obj,name):
            rows[key].append(v)
        print(name,[(v['field'],v['status'],v['root'],v['maximum']) for v in rows['edge'][-2:]],flush=True)
    a.finish(rows,'sensitivity_')


if __name__=='__main__':
    run()
