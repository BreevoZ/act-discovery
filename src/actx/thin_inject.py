"""Z35. Actual positions and masks with known single-source-only brightness laws."""
import numpy as np
from . import thin_measure as a

t,m,s=a.t,a.m,a.s
NAMES=['core','extended','low_bright','high_bright','broad']
AMP=.1
WIDTH=4.


def templates():
    """All legal unit-count models in the exact survey shell basis."""
    r=t.f.RADIUS
    mid=.5*(r+np.r_[0.,r[:-1]])
    core=(r<=1.6).astype(float)
    outer=np.exp(-.5*(mid/WIDTH)**2)
    broad=1./(1.+(mid/6.)**2)
    multiplier=np.array([2.,1.5,.4,.1])
    return AMP*np.stack([np.tile(core,m.G),np.tile(outer,m.G),
                np.kron(multiplier,outer),np.kron(multiplier[::-1],outer),
                np.tile(broad,m.G)],axis=1)


def evaluate(problem):
    coeff=templates()
    sim=t.injection(problem,coeff)
    for j,name in enumerate(NAMES):
        for k,w in enumerate(coeff[:,j]):
            z,x=divmod(k,m.R)
            yield 'templates',dict(law=name,z0=t.f.ZS[z],z1=t.f.ZS[z+1],
                  r0=t.f.RADIUS[x-1] if x else 0.,r1=t.f.RADIUS[x],brightness=w)
    full=None
    for p in a.RATES[::-1]:
        res,details=t.diagnose(sim,p)
        if p==1.:
            full=res
            np.testing.assert_allclose(details['beta'],np.broadcast_to(coeff,details['beta'].shape),
                                       rtol=1.e-9,atol=2.e-11)
            np.testing.assert_allclose(res['residual'].value,0.,atol=2.e-11)
            np.testing.assert_allclose(res['residual'].score,0.,atol=2.e-11)
            np.testing.assert_allclose(res['gain'].value,1.,atol=1.e-12)
        for row in t.check(sim,p,res,seed=291834):
            yield 'derivative',dict(p=p,**row)
        vals=a.effects(res,full,p)
        for name,geo,std,peak in a.grid(sim.problem.block,vals,False):
            for i,case in enumerate(m.CASES):
                if i and p not in (1.,.5):
                    continue
                for j,law in enumerate(NAMES):
                    yield 'synthetic',dict(p=p,case=case,law=law,term=name,
                         value=vals[name].value[i,j],se=std[i,j],peak=peak[i,j],**geo)
        for j,law in enumerate(NAMES):
            yield 'pixel',dict(p=p,law=law,gain=res['gain'].value[j],
                     se=s.se(res['gain'].score[:,j]),truth=details['power'][j],
                     cross=details['cross'][j],pred=details['pred'][j])
        print('injections',p,res['observed'].value[0],res['residual'].value[0],flush=True)


def run():
    ref,z=m.collect()
    rows={key:[] for key in ['templates','derivative','synthetic','pixel']}
    for key,row in evaluate(t.prepare(ref,z)):
        rows[key].append(row)
    a.finish(rows,'thin_inject_')


if __name__=='__main__':
    run()
