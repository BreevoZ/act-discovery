"""Z34. Geographic profile prediction with a partition of the survey-weight gain."""
from dataclasses import dataclass
from itertools import combinations,permutations
import numpy as np
from . import member_mark_projection as mp,member_stats as s

f=s.f
FIELDS=s.FIELDS
CASES=mp.CASES
MARKS=mp.LABELS
FACTORS=mp.mk.COMPONENTS
FULL=''.join(FACTORS)
SUBSETS=[''.join(v) or 'base' for n in range(5) for v in combinations(FACTORS,n)]
MODELS={name:((name,) if name!='base' else ()) for name in SUBSETS}
MODELS.update({name:(name,) for name in ['U','shuffle','cap','N','F','H','binary']})
MODELS.update({
    'UN':('U','N'),'UF':('U','F'),'UH':('U','H'),'UNF':('U','N','F'),
    'UNFH':('U','N','F','H'),'Ub':('U','binary'),'capN':('cap','N'),
    'UNx':('U','N','product'),'UNFHx':('U','N','F','H','product'),
    'local_other':('DIZ','L'),'separate':tuple(FACTORS),'each_N':tuple(FACTORS)+('N',),
    'each_NFH':tuple(FACTORS)+('N','F','H'),
    'WN':(FULL,'N'),'WF':(FULL,'F'),'WNFH':(FULL,'N','F','H'),
    'NFH':('N','F','H'),'shuffleN':('shuffle','N'),'U_FH':('U','F','H')})
OUTSIDE=['base','DIZ','L',FULL,'U','shuffle','N','UN','UF','UNFH','UNFHx','WN','WNFH']


def components(name):
    if name in MARKS:
        return [name]
    if name in SUBSETS and name!='base':
        return list(name)
    raise KeyError(name)


def design(names):
    """Every extra profile contains four redshift bins and five angular rings."""
    n=mp.UNIT+len(names)*mp.PER
    b=np.zeros((mp.COLS,n))
    b[:mp.UNIT,:mp.UNIT]=np.eye(mp.UNIT)
    for j,name in enumerate(names):
        lo=mp.UNIT+j*mp.PER
        for item in components(name):
            b[mp.span(item),lo:lo+mp.PER]=np.eye(mp.PER)
    if np.any(b.sum(axis=1)>1.):
        raise ValueError('overlapping component columns')
    return b


def allocation():
    """Linear combinations of 16 different profile predictions, with a common unit basis."""
    a=np.zeros((len(FACTORS),len(SUBSETS)))
    orders=list(permutations(FACTORS))
    for seq in orders:
        prev='base'
        for j,name in enumerate(seq):
            now=''.join(k for k in FACTORS if k in seq[:j+1])
            a[FACTORS.index(name),SUBSETS.index(now)]+=1./len(orders)
            a[FACTORS.index(name),SUBSETS.index(prev)]-=1./len(orders)
            prev=now
    goal=np.zeros(len(SUBSETS))
    goal[[0,-1]]=[-1.,1.]
    np.testing.assert_allclose(a.sum(axis=0),goal,atol=1.e-15)
    return a


@dataclass
class Library:
    """Plane residualization occurs before any source coordinates are changed."""
    ref: object
    z: dict
    cov: np.ndarray

    @classmethod
    def load(cls,ref,z,outside=False):
        if tuple(ref.cases)!=CASES:
            raise ValueError('anchor cases')
        return cls(ref,z,f.residualize(mp.expand(z,outside)))

    def problem(self,key,gap=24.):
        b=design(MODELS[key])
        # Keep active rows, with unit columns already in native order.
        rows=b.sum(axis=1)>0.
        keep=b[rows]
        x=self.cov[:,:mp.COLS,:mp.COLS]
        if len(keep)==keep.shape[1] and np.array_equal(keep,np.eye(len(keep))):
            gram=x[:,rows][:,:,rows]
        else:
            gram=keep.T@(x[:,rows][:,:,rows]@keep)
        gram=np.ascontiguousarray(gram)
        xy=b.T@self.cov[:,:mp.COLS,mp.COLS:]
        power=np.diagonal(self.cov[:,mp.COLS:,mp.COLS:],axis1=1,axis2=2)
        ref,z=self.ref,self.z
        size,change=f.projected(ref)
        kernel=(z['proj']@b).reshape(len(ref.blocks),len(ref.cases),3,-1)
        p=f.Problem(ref.blocks,f.training(ref.blocks,gap),gram,xy,power,kernel[:,:,0],
           kernel[:,:,1:],size,change,ref.target,z['direct'][:,:,1:])
        np.testing.assert_allclose(f.survey(p,p.observed,p.centered),ref.delta,atol=5.e-10,rtol=0.)
        return p


def packed(y,dy):
    return np.concatenate([y[None],dy],axis=0)


def vector(d):
    return packed(d['prediction'],d['prediction_score'])


def observed(d):
    return packed(d['truth'],d['truth_score'])


def saved(d):
    return packed(d['gain'],d['pixel_score'])


def attributed(results):
    """Marginal changes of the statistic, including its regional derivatives."""
    a=allocation()
    values=np.stack([results[k] for k in SUBSETS])
    ret=np.tensordot(a,values,axes=1)
    np.testing.assert_allclose(ret.sum(axis=0),values[-1]-values[0],atol=1.e-10)
    return dict(zip(FACTORS,ret))

def split_columns(unit,full,parts):
    """At a shared slope, split a change into additions orthogonal to the old design.

    Each part supplies the extra sky projections and its training cross-product
    with the original columns. Their sum is the additional block in full.
    """
    a=f.fit(unit)
    b=f.fit(full)
    d=unit.gram.shape[1]
    g,c,_=unit.kernel.shape
    slope=b.beta[:,d:]
    weight=a.solve(unit.kernel.swapaxes(1,2)).swapaxes(1,2)
    fields=slope.shape[-1]
    extra=[]
    pieces=[]
    for name,(cross,kernel,mean) in parts.items():
        # A = (X'X)^-1 X'M, fitted separately in every test region.
        coef=a.solve(f.mix(unit.train,cross))
        projected=coef@slope
        pk=unit.kernel@coef
        pm=np.einsum('gcip,gpq->gciq',unit.mean,coef)
        # Compute the derivative due to the change of A at fixed common slope.
        dc=np.empty((g,c,fields))
        for h in range(g):
            rhs=cross[h]@slope-unit.gram[h]@projected
            dc[h]=-np.einsum('g,gcp,gpf->cf',unit.train[:,h],weight,rhs)
        for key,x,y,grad in [('direct',kernel,mean,0.),('partial',kernel-pk,mean-pm,dc)]:
            u=x@slope
            q=np.einsum('gcip,gpf->gcif',y,slope)
            pieces.append((name,key,u.sum(axis=0),f.survey(unit,u,q)+grad))
            extra.append(np.concatenate([np.zeros_like(unit.kernel),x],axis=2))
    training,_=f.learning(full,b,np.concatenate(extra,axis=1))
    output={}
    for j,(name,key,u,t) in enumerate(pieces):
        score=t+training[:,(j+1)*c:(j+2)*c]
        np.testing.assert_allclose(score.sum(axis=0),0.,atol=3.e-9)
        output[name,key]=packed(u,score)
    return output


def nested(unit,full,names):
    """A partition into distinct groups of extra columns for an ordinary nested model."""
    d=unit.kernel.shape[2]
    n=full.kernel.shape[2]-d
    if n!=len(names)*mp.PER:
        raise ValueError('nested profiles')
    pieces={}
    for j,name in enumerate(names):
        mask=(np.arange(n)//mp.PER==j).astype(float)
        pieces[name]=(full.gram[:,:d,d:]*mask,full.kernel[:,:,d:]*mask,full.mean[:,:,:,d:]*mask)
    return split_columns(unit,full,pieces)


def split_weight(lib,unit,full):
    """Partition the single extra weight profile using its four additive source terms."""
    g,c,_=unit.kernel.shape
    pieces={}
    for name in FACTORS:
        index=mp.span(name)
        cov=lib.cov[:,:mp.UNIT,index]
        x=lib.z['proj'][:,:,index].reshape(g,c,3,-1)
        pieces[name]=(cov,x[:,:,0],x[:,:,1:])
    return split_columns(unit,full,pieces)


def check_sum(pieces,contrast):
    values=[v for (k,t),v in pieces.items() if t=='partial']
    np.testing.assert_allclose(sum(values),contrast,atol=3.e-10,rtol=1.e-9)


def partition(lib,pred):
    base=lib.problem('base')
    for key in [FULL,'UN','UNFH']:
        big=lib.problem(key)
        if key==FULL:
            v=split_weight(lib,base,big)
        else:
            v=nested(base,big,MODELS[key])
        check_sum(v,pred[key]-pred['base'])
        yield key,v
