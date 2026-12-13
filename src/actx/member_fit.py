"""Z33. Analytic propagation through both survey ratios and remote profile training."""
from dataclasses import dataclass
import numpy as np
from . import member_projection as m,ilc_adjoint as adj

sh,a=m.shells,m.a
F=len(m.FIELDS)
RADIUS=sh.RADII
ZS=sh.ZEDGES
BINS=sh.SHAPE
SPECS={'base':('unit',24.,False),'all':('unit',0.,False),'remote':('unit',60.,False),
       'short':('short',24.,False),'medium':('medium',24.,False),'large':('large',24.,False),
       'coarse':('coarse',24.,False),'one_z':('one_z',24.,False),
       'weight':('weight',24.,False),'joint':('joint',24.,False),
       'outside':('unit',24.,True)}
TRUNC={'short':3.7,'medium':12.,'large':26.}


def design(key):
    """The column span controls resolution and whether survey weights enter."""
    index=np.arange(sh.NCOL).reshape(BINS)
    unit=index[:,0]
    eye=np.eye(sh.NCOL)
    if key=='joint':
        return eye
    if key=='weight':
        return eye[:,index[:,1].ravel()]
    if key=='one_z':
        return eye[unit].sum(axis=0).T
    if key=='coarse':
        upper=np.array([2.5,5.5,12.,26.,60.])
        j=np.searchsorted(upper,RADIUS)
        b=np.zeros((sh.NCOL,len(unit),len(upper)))
        b[unit,np.arange(len(unit))[:,None],j]=1.
        return b.reshape(sh.NCOL,-1)
    if key=='unit' or key in TRUNC:
        return eye[:,unit[:,RADIUS<=TRUNC.get(key,RADIUS[-1])].ravel()]
    raise KeyError(key)


def residualize(gram,dimension=m.NPLANE):
    """Remove one plane per training cell. A singular nuisance span is allowed."""
    a0=gram[:,:dimension,:dimension]
    b=gram[:,:dimension,dimension:]
    w=gram[:,dimension:,dimension:]
    iq=np.linalg.pinv(a0,rcond=1.e-12,hermitian=True)
    out=w-b.swapaxes(-2,-1)@iq@b
    return .5*(out+out.swapaxes(-2,-1))


def training(blocks,gap):
    x=np.array([adj.center(k)[0] for k in blocks])
    delta=abs((x[:,None]-x+180.)%360.-180.)
    return (delta>=gap).astype(float)


def mix(x,y):
    return (x@y.reshape(len(y),-1)).reshape((len(x),)+y.shape[1:])


def projected(ref):
    """Mass, optical numerator and random mean in the rank-two trace basis."""
    # With h=t Q/2, the projection is h times the random mean along Q.
    h=ref.optical@a.al.Q*.5
    z=ref.size/ref.total
    t=h/ref.total[:,None]
    change=t-z[:,:,None]*t.sum(axis=0)
    np.testing.assert_allclose(change.sum(axis=0),0.,atol=1.e-12)
    return z,change


@dataclass
class Problem:
    block: np.ndarray
    train: np.ndarray
    gram: np.ndarray
    xy: np.ndarray
    power: np.ndarray
    kernel: np.ndarray
    mean: np.ndarray
    size: np.ndarray
    change: np.ndarray
    observed: np.ndarray
    centered: np.ndarray

    def maps(self,weights):
        """Recompute the exact centered score and projections at new area weights."""
        x=weights[:,None]
        z=(x*self.size).sum(axis=0)
        if z.min()<=0.:
            raise ValueError('empty sample')
        eps=np.einsum('g,gci->ci',weights,self.change)/z[:,None]
        def total(value,mean):
            correction=np.einsum('gcip,ci->gcp',mean,eps)
            return (value-correction)*(x/z)[:,:,None]
        return total(self.observed,self.centered),total(self.kernel,self.mean)


def problem(ref,z,key):
    spec,gap,mask=SPECS[key]
    design0=design(spec)
    x=residualize(z['moment'][:,int(mask)])
    gram=design0.T@x[:,:-F,:-F]@design0
    xy=design0.T@x[:,:-F,-F:]
    power=np.diagonal(x[:,-F:,-F:],axis1=1,axis2=2)
    proj=(z['proj']@design0).reshape(len(x),len(ref.cases),3,-1)
    sky=z['direct'][:,:,1:]
    size,change=projected(ref)
    p=Problem(ref.blocks,training(ref.blocks,gap),gram,xy,power,proj[:,:,0],
              proj[:,:,1:],size,change,ref.target,sky)
    score=survey(p,p.observed,p.centered)
    np.testing.assert_allclose(score,ref.delta,atol=5.e-10,rtol=0.)
    return p


def survey(p,v,y):
    """Area derivative of weighted responses v with the fitted profiles fixed."""
    return (v-p.size[:,:,None]*v.sum(axis=0)-
            np.einsum('gci,cif->gcf',p.change,y.sum(axis=0)))


@dataclass
class Solution:
    beta: np.ndarray
    scale: np.ndarray
    scaled: np.ndarray
    groups: np.ndarray
    index: np.ndarray

    def solve(self,rhs):
        sc=self.scale[self.index,:,None]
        return np.linalg.solve(self.scaled[self.index],rhs/sc)/sc


def fit(p,weights=None):
    """Group identical geographic training sets and scale columns before solving."""
    if weights is None:
        weights=np.ones(len(p.block))
    if (weights.shape!=(len(p.block),) or not np.isfinite(weights).all() or (weights<0.).any()):
        raise ValueError('regional weights')
    train,index=np.unique(p.train,axis=0,return_inverse=True)
    index=index.ravel()
    mat=train*weights
    gram=mix(mat,p.gram)
    xy=mix(mat,p.xy)
    scale=np.diagonal(gram,axis1=1,axis2=2)
    if scale.min()<=0.:
        raise ArithmeticError('empty column')
    scale=np.sqrt(scale)
    scaled=gram/scale[:,:,None]/scale[:,None,:]
    b=np.linalg.solve(scaled,xy/scale[:,:,None])/scale[:,:,None]
    if not np.isfinite(b).all():
        raise ArithmeticError('bad fit')
    return Solution(b[index],scale,scaled,train,index)


def evaluate(p,weights):
    """Direct nonlinear refit for deletion and derivative checks."""
    y,w=p.maps(weights)
    b=fit(p,weights).beta
    return y.sum(axis=0),np.einsum('gci,gif->cf',w,b)


def learning(p,sol,xtra=None):
    """Differentiate each remote profile with respect to every training region.

    xtra can contain additional test projections, such as single-annulus parts.
    The pixel gain derivative uses a separate functional per map.
    """
    beta=sol.beta
    g,d,f=beta.shape
    x=p.kernel if xtra is None else np.concatenate([p.kernel,xtra],axis=1)
    left=sol.solve(x.swapaxes(1,2)).swapaxes(1,2)
    gradient=p.xy-p.gram@beta
    val=2.*sol.solve(gradient)
    prediction=np.zeros((g,x.shape[1],f))
    improvement=np.zeros((g,f))
    # Grouping solution columns keeps temporary storage linear in the sky area.
    coeff=beta.transpose(1,0,2).reshape(d,-1)
    for j in range(g):
        influence=p.xy[j]-(p.gram[j]@coeff).reshape(d,g,f).swapaxes(0,1)
        influence*=p.train[:,j,None,None]
        prediction[j]=np.einsum('gcd,gdf->cf',left,influence)
        improvement[j]=np.einsum('gdf,gdf->f',val,influence)
    np.testing.assert_allclose(prediction.sum(axis=0),0.,atol=1.e-8)
    np.testing.assert_allclose(improvement.sum(axis=0),0.,atol=1.e-7)
    return prediction,improvement


def pixel(p,sol,change):
    """Fraction of residualized sky power saved by prediction on held-out pixels."""
    b=sol.beta
    base=p.power.sum(axis=0)
    cross=(b*p.xy).sum(axis=1)
    pred=(b*(p.gram@b)).sum(axis=1)
    gain=2.*cross-pred
    ratio=gain.sum(axis=0)/base
    score=(gain-p.power*ratio+change)/base
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-8)
    return dict(gain=ratio,pixel_score=score,power=base,
                cross=cross.sum(axis=0),pred=pred.sum(axis=0))


def diagnose(p):
    sol=fit(p)
    ev=np.linalg.eigvalsh(sol.scaled)
    if ev.min()<=1.e-9:
        raise ArithmeticError('unstable profile rank')
    pred=p.kernel@sol.beta
    avg=np.einsum('gcjp,gpf->gcjf',p.mean,sol.beta)
    beta_change,gain_change=learning(p,sol)
    opt=survey(p,pred,avg)
    obs=survey(p,p.observed,p.centered)
    result=dict(truth=p.observed.sum(axis=0),prediction=pred.sum(axis=0),
        truth_score=obs,optical=opt,training=beta_change,prediction_score=opt+beta_change,
        condition=ev[:,-1]/ev[:,0],floor=ev[:,0],ceiling=ev[:,-1],
        **pixel(p,sol,gain_change))
    for name in ['truth_score','optical','prediction_score']:
        np.testing.assert_allclose(result[name].sum(axis=0),0.,atol=1.e-8)
    return sol,result
