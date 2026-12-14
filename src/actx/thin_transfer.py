"""Z35. Exact average-loss thinning, with all derivatives of the optical centering."""
from dataclasses import dataclass,replace
import numpy as np
from . import member_fit as f,thin_mean as m


@dataclass
class Joint:
    problem: f.Problem
    shot: np.ndarray
    raw: np.ndarray
    cov: np.ndarray
    which: np.ndarray

    def adjust(self,rate):
        r=extra(rate)
        return replace(self.problem,gram=self.problem.gram+r*self.shot)

    def centered(self,w):
        """Repeated terms are weighted twice in the survey mean."""
        p=self.problem
        norm=w@p.size
        if np.any(norm<=0.):
            raise ValueError('empty sample')
        slot=np.where(self.which>=0,w[self.which],0.)
        h=np.einsum('gs,gscrd->gcrd',slot,self.cov)/norm[None,:,None,None]
        u=(w[:,None]/norm)[:,:,None,None]
        return u*(self.raw-h),u*self.raw

    def evaluate(self,w,rate):
        p=self.adjust(rate)
        obs,base=p.maps(w)
        b=f.fit(p,w).beta
        shared,unsub=self.centered(w)
        def project(kernel):
            return np.einsum('g...d,gdf->...f',kernel,b)
        first,second=project(shared).transpose(1,0,2)
        left,right=project(unsub).transpose(1,0,2)
        value=project(base)
        power=w@p.power
        pred=(b*(p.gram@b)).sum(axis=1)
        gain=w@(2.*(b*p.xy).sum(axis=1)-pred)/power
        return dict(observed=obs.sum(axis=0),independent=value,
               shared=value+extra(rate)*(first+second),anchor=first,neighbor=second,
               left=left,right=right,gain=gain)


def extra(rate):
    if not 0.<rate<=1.:
        raise ValueError('retention')
    return 1./rate-1.


def prepare(ref,z,key='base'):
    p=f.problem(ref,z,key)
    design,_,outside=f.SPECS[key]
    mat=f.design(design)
    shot=mat.T@m.global_gram(z['shot'][:,int(outside)])@mat
    return Joint(p,shot,z['raw']@mat,z['cov']@mat,z['which'])


@dataclass
class Measurement:
    value: np.ndarray
    score: np.ndarray

    def __add__(self,a):
        return Measurement(self.value+a.value,self.score+a.score)

    def __sub__(self,a):
        return Measurement(self.value-a.value,self.score-a.score)

    def __mul__(self,s):
        return Measurement(self.value*s,self.score*s)


def diagnose(joint,rate):
    """Derivatives combine the training losses, test sky, and optical areas of K and J."""
    p=joint.adjust(rate)
    sol=f.fit(p)
    ev=np.linalg.eigvalsh(sol.scaled)
    if ev.min()<=1.e-9:
        raise ArithmeticError('rank of training problem')
    b=sol.beta
    g,c,d=p.kernel.shape
    pair=joint.raw-joint.cov.sum(axis=1)
    ext=np.concatenate([pair,joint.raw],axis=2)
    more=ext.transpose(0,2,1,3).reshape(g,4*c,d)
    training,improvement=f.learning(p,sol,more)
    by_term=training.reshape(g,5,c,-1)
    pred=p.kernel@b
    avg=np.einsum('gcjd,gdf->gcjf',p.mean,b)
    opt=f.survey(p,pred,avg)
    # Scatter the negative cross term to the optical cells, which need not own the sky.
    by_area=np.zeros((g,c,2,b.shape[-1]))
    rows,slot=np.where(joint.which>=0)
    projected=np.einsum('ncrd,ndf->ncrf',joint.cov[rows,slot],b[rows])
    np.add.at(by_area,joint.which[rows,slot],projected)
    adjust=p.size[:,:,None,None]*by_area.sum(axis=0)-by_area
    endpoint=np.einsum('gcrd,gdf->gcrf',ext,b)
    delta=endpoint-p.size[:,:,None,None]*endpoint.sum(axis=0)
    delta[:,:,:2]+=adjust
    result=dict(observed=Measurement(p.observed.sum(axis=0),f.survey(p,p.observed,p.centered)),
                independent=Measurement(pred.sum(axis=0),opt+by_term[:,0]))
    for r,key in enumerate(['anchor','neighbor','left','right']):
        result[key]=Measurement(endpoint[:,:,r].sum(axis=0),delta[:,:,r]+by_term[:,r+1])
    same=result['anchor']+result['neighbor']
    result['both']=same
    result['distinct']=result['independent']-same
    result['mean_anchor']=result['anchor']-result['left']
    result['mean_neighbor']=result['neighbor']-result['right']
    result['shared']=result['independent']+same*extra(rate)
    result['residual']=result['observed']-result['shared']
    gain=f.pixel(p,sol,improvement)
    result['gain']=Measurement(gain['gain'],gain['pixel_score'])
    for obs in result.values():
        if not np.isfinite(obs.value).all():
            raise ArithmeticError('bad estimate')
        np.testing.assert_allclose(obs.score.sum(axis=0),0.,atol=2.e-8)
    info=dict(beta=b,condition=(ev[:,-1]/ev[:,0]).max(),low=ev.min(),
              high=ev.max(),training=by_term[:,0]+extra(rate)*by_term[:,1:3].sum(axis=1),
              cross=gain['cross'],pred=gain['pred'],power=gain['power'])
    return result,info


def injection(joint,coeff):
    """Identical response per source within a bin, no extra microwave pair term."""
    p=joint.problem
    r=p.gram@coeff
    truth=p.kernel@coeff
    centered=p.mean@coeff
    power=(r*coeff).sum(axis=1)
    if power.sum(axis=0).min()<=0.:
        raise ArithmeticError('empty synthetic sky')
    return replace(joint,problem=replace(p,xy=r,power=power,observed=truth,centered=centered))


def check(joint,rate,results,seed=889314,eps=2.e-5):
    n=len(joint.problem.block)
    rng=np.random.default_rng(seed)
    w=np.ones(n)
    d=rng.uniform(-1.,1.,n)
    a,b=(joint.evaluate(w+t*eps*d,rate) for t in [1.,-1.])
    central=joint.evaluate(w,rate)
    for key,estimate in central.items():
        x=results[key]
        np.testing.assert_allclose(estimate,x.value,rtol=5.e-11,atol=5.e-11)
        direct=(a[key]-b[key])/(2.*eps)
        model=np.einsum('g,g...->...',d,x.score)
        np.testing.assert_allclose(direct,model,rtol=5.e-7,atol=1.e-8)
        yield dict(seed=seed,eps=eps,term=key,level_error=abs(estimate-x.value).max(),
            derivative_error=abs(direct-model).max(),slope=abs(model).max(),
            sum_error=abs(x.score.sum(axis=0)).max())
