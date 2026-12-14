"""Z39b. A finite-screen coupling and checks with fully displaced masks."""
from itertools import combinations
import numpy as np
from scipy.stats import t as student
from . import translation_stats as a

m,s=a.m,a.s
N=80
K=16
R=20
CASES=[('equal',1.,4,0.),('excluded',1.,1,0.),('no_signal',0.,1,0.),
       ('correlated',1.,1,.4),('opposite',1.,7,0.)]
DRAWS=512
AREAS=96
SEED=127605


def contrasts(y):
    """Input square tables. Use only columns and rows supplied, no fixed position."""
    n=y.shape[-1]
    if y.shape[-2]!=n or n<2:
        raise ValueError('square')
    diag=np.trace(y,axis1=-1,axis2=-2)/n
    off=(y.sum(axis=(-2,-1))-n*diag)/(n*(n-1))
    return diag,off,diag-off


def pair(y,i,j):
    return (y[...,i,i]+y[...,j,j]-y[...,i,j]-y[...,j,i])*.5


def sample(rng,b,areas,mean,keep,common):
    shape=(b,areas,N)
    # System responses can have large geographic effects. The screen uses no responses.
    signal=mean+rng.normal(size=(b,areas,1))*.55+rng.normal(size=shape)*1.6
    # In a random ordering, first K locations are tagged, exactly keep survive.
    positions=rng.random((b,areas,m.SHIFTS,N))
    order=positions.argsort(axis=-1).argsort(axis=-1)
    if common:
        copy=rng.random((b,areas))<common
        order[copy]=order[copy,:1,:]
    tag=order<K
    strict=(order<keep)|((order>=K)&(order<K+R-keep))
    if not ((tag.sum(axis=-1)==K).all() and (strict.sum(axis=-1)==R).all()
       and ((strict&tag).sum(axis=-1)==keep).all()):
        raise ArithmeticError('invalid screen')
    response=(strict/R-1./N)*signal[:,:,None,:]
    matrix=response@np.swapaxes(tag.astype(float),-1,-2)
    diag,off,coupling=contrasts(matrix[...,1:,1:])
    net=response[...,1:,:].sum(axis=-1).mean(axis=-1)
    d=np.einsum('uij,...ij->...u',m.D,matrix)
    np.testing.assert_allclose(d[...,1:].mean(axis=-1),coupling,atol=1.e-12)
    # A direct covariance of per-system responses and tags, summed over fixed systems.
    center=tag[...,1:,:]-tag[...,1:,:].mean(axis=-2,keepdims=True)
    cov=(center*response[...,1:,:]).sum(axis=(-2,-1))/(m.SHIFTS-2)
    np.testing.assert_allclose(cov,coupling,atol=1.e-12)
    return np.stack([net,diag,off,coupling,d[...,0]-coupling],axis=-1)


def simulated():
    for j,(case,mean,keep,corr) in enumerate(CASES):
        rng=np.random.default_rng([SEED,j])
        pieces=[sample(rng,min(DRAWS-start,16),AREAS,mean,keep,corr)
               for start in range(0,DRAWS,16)]
        z=np.concatenate(pieces)
        d=mean*(keep/R-K/N)
        expected=[0.,d,corr*d,(1.-corr)*d,0.]
        for k,field in enumerate(['total','aligned','crossed','coupling','extra']):
            y=z[:,:,k]
            point=y.mean(axis=1)
            sd=y.std(axis=1,ddof=1)/np.sqrt(AREAS)
            t=student.ppf(.975,AREAS-1)
            diff=abs(point-expected[k])
            yield dict(case=case,mean=mean,keep=keep,common=corr,field=field,
                 expected=expected[k],estimate=point.mean(),sd=point.std(ddof=1),
                 mcse=point.std(ddof=1)/np.sqrt(len(y)),mean_se=sd.mean(),
                 coverage=np.mean(diff<=t*sd+1.e-13),draws=len(y),groups=AREAS,
                 seed=SEED,systems=N,tagged=K,retained=R)


def reduce(y,field,window):
    start=m.column(field)
    z=y[..., :,5,m.WIN.index(window),start+1:start+1+m.SHIFTS]
    shifted=z[...,1:,1:]
    diag,off,net=contrasts(shifted)
    goal=m.measure(y,'local',field,'coupling','moved',window)
    np.testing.assert_allclose(net,goal,atol=2.e-13)
    pairs=list(combinations(range(1,m.SHIFTS),2))
    full=[pair(z,i,j) for i,j in pairs]
    np.testing.assert_allclose(np.mean(full,axis=0),goal,atol=2.e-13)
    values=[('mean',0,0,net),('diagonal',0,0,diag),('off',0,0,off)]
    for (i,j),value in zip(pairs,full):
        values.append(('pair',m.OFFSETS[i],m.OFFSETS[j],value))
    for j in range(1,m.SHIFTS):
        idx=[h for h in range(1,m.SHIFTS) if h!=j]
        part=np.take(np.take(z,idx,axis=-2),idx,axis=-1)
        values.append(('omit',m.OFFSETS[j],0,contrasts(part)[-1]))
    diff=np.array([abs(m.OFFSETS[i]-m.OFFSETS[j]) for i,j in pairs])
    for step in np.unique(diff):
        values.append(('separation',step,0,np.mean(
            [v for v,use in zip(full,diff==step) if use],axis=0)))
    return values


def measures(area,raw):
    val,u=m.estimate(m.parts(raw))
    for key in a.select_fields(area):
        if key not in m.t.FIELDS:
            continue
        for window in m.WIN:
            for row,score in zip(reduce(val,key,window),reduce(u,key,window)):
                desc,i,j,value=row
                if (desc,i,j)!=score[:3]:
                    raise ValueError('contrast')
                yield dict(area=area,field=key,window=window,test=desc,left=i,right=j,
                          groups=len(u),**s.inference(value,score[-1]))


def run():
    z,_=a.ex.collect(read_only=True)
    out={'screen':list(simulated()),'displaced':[]}
    for area in a.t.CAPS:
        b,raw=m.select(z,area)
        out['displaced'].extend(measures(area,raw))
    a.finish(out)
    for v in out['screen']:
        if v['field']=='coupling':
            print(v['case'],v['expected'],v['estimate'],v['mcse'],v['coverage'])


if __name__=='__main__':
    run()
