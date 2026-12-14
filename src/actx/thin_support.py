"""Z35b. Angular support scan and exact balancing relation at any retention fraction."""
from dataclasses import replace
import numpy as np
from . import thin_mc as mc

t,a,inj=mc.t,mc.a,mc.inj
f=t.f
R=f.RADIUS
M=len(R)
Z=len(f.ZS)-1
N=Z*M
SUPPORT=3.7
PIVOT=np.flatnonzero(R==SUPPORT).item()+1
STEP=inj.AMP
F=len(a.NAMES)
PRODUCTS=[a.NAMES.index(x) for x in a.s.PRIMARY]


def rays():
    """Extreme rays of nonnegative profiles decreasing separately within each z bin."""
    v=np.triu(np.ones((M,M)))*STEP
    independent=np.kron(np.eye(Z),v)
    shared=np.tile(v,(Z,1))
    return np.column_stack([shared,independent])


def coefficients():
    return np.column_stack([inj.templates(),rays()])


def keys():
    rows=[dict(kind='map',field=field,bin=-1,edge=-1.) for field in a.NAMES]
    rows.extend([dict(kind='fixed',field=name,bin=-1,edge=-1.) for name in inj.NAMES])
    for z in range(-1,Z):
        for r in R:
            rows.append(dict(kind='step',field='common' if z<0 else 'bin'+str(z),bin=z,edge=r))
    return rows


def select(j,cases):
    """Choose optical estimands without modifying any training quantities."""
    p=j.problem
    args={name:getattr(p,name)[:,cases] for name in [
         'kernel','mean','size','change','observed','centered']}
    return replace(j,problem=replace(p,**args),raw=j.raw[:,cases],cov=j.cov[:,:,cases])


def upto(k):
    if not 1<=k<=M:
        raise ValueError('support')
    return np.arange(N).reshape(Z,M)[:,:k].ravel()


def training_gram(p,mat):
    rows,ix=np.unique(p.train,axis=0,return_inverse=True)
    return f.mix(rows,mat)[ix.ravel()]


def factor(j,full,half,rate):
    """Prediction difference with fixed training cells. Also compute p -> 0 limit."""
    p=j.problem
    sol=f.fit(p)
    g=training_gram(p,p.gram)
    h=training_gram(p,j.shot)
    e=(j.raw-j.cov.sum(axis=1)).sum(axis=2)
    x=p.kernel
    defect=e-x@sol.solve(h)
    ratefit=f.fit(j.adjust(rate))
    change=t.extra(rate)*np.einsum('gci,gif->cf',defect,ratefit.beta)
    expect=half['shared'].value-full['shared'].value
    np.testing.assert_allclose(change,expect,atol=2.e-11)
    b=training_gram(p,p.xy)
    limit=np.einsum('gci,gif->cf',e,np.linalg.solve(h,b))
    near=1.e-8
    bt=f.fit(j.adjust(near)).beta
    direct=np.einsum('gci,gif->cf',x+t.extra(near)*e,bt)
    np.testing.assert_allclose(limit,direct,atol=1.e-8,rtol=2.e-5)
    # In the covariance of each fit, compare the map of repeated terms to that predicted by G.
    def norm(y):
        return np.sqrt((y*np.linalg.solve(g,y.swapaxes(1,2)).swapaxes(1,2)).sum(axis=(0,2)))
    return dict(defect=defect,change=change,limit=limit,error=abs(expect-change).max(),
               limit_error=abs(direct-limit).max(),relative=norm(defect)/norm(e))


def residualize_outer(j,q,bfull,bshort,rate):
    """Split a change of support into new rings and the corresponding inner response."""
    p=j.adjust(rate)
    e=(j.raw-j.cov.sum(axis=1)).sum(axis=2)
    kernel=p.kernel+t.extra(rate)*e
    ix=upto(q)
    rest=np.setdiff1d(np.arange(N),ix)
    gram=training_gram(p,p.gram)
    rotation=np.linalg.solve(gram[:,ix][:,:,ix],gram[:,ix][:,:,rest])
    delta=bfull[:,ix]-bshort
    np.testing.assert_allclose(delta,-rotation@bfull[:,rest],atol=1.e-10)
    raw=(kernel[:,:,rest]@bfull[:,rest]).sum(axis=0)
    inside=(kernel[:,:,ix]@delta).sum(axis=0)
    effective=kernel[:,:,rest]-kernel[:,:,ix]@rotation
    part=np.einsum('gcr,grf->crf',effective,bfull[:,rest])
    np.testing.assert_allclose(raw+inside,part.sum(axis=1),atol=2.e-11)
    return dict(raw=raw,inner=inside,part=part,columns=rest)


def trace(j,k):
    sub=mc.slim(j,upto(k))
    full,first=t.diagnose(sub,1.)
    half,second=t.diagnose(sub,.5)
    plus=factor(sub,full,half,.5)
    delta=half['shared']-full['shared']
    terms=dict(change=delta,refit=half['independent']-full['shared'],
          reuse=half['both'],lhs=half['anchor'],rhs=half['neighbor'],
          observed=full['observed'],prediction=full['shared'],retained=half['shared'],
          initial=full['residual'],residual=half['residual'])
    return terms,plus,(first['beta'],second['beta'])


def verify_profile_span(k,terms):
    """Every step within support and the core law fit exactly before thinning."""
    allowed=np.array([bool((q['kind']=='step' and q['edge']<=R[k-1]) or
                         (q['field']=='core' and k>=2)) for q in keys()])
    np.testing.assert_allclose(terms['initial'].value[:,allowed],0.,atol=5.e-11)
    np.testing.assert_allclose(terms['initial'].score[:,:,allowed],0.,atol=5.e-11)


def paths(real):
    combined=mc.combine(real,t.injection(real,coefficients()))
    if len(keys())!=combined.problem.xy.shape[-1]:
        raise ValueError('sky dimensions')
    main=select(combined,[0])
    steps=[]
    for k in range(1,M+1):
        res,info,beta=trace(main,k)
        verify_profile_span(k,res)
        if k in (PIVOT,M):
            alt,_,_=trace(real,k)
            np.testing.assert_allclose(alt['change'].value[0],res['change'].value[0,:F],atol=2.e-11)
            np.testing.assert_allclose(alt['change'].score[:,0],res['change'].score[:,0,:F],atol=2.e-11)
        else:
            alt=None
        steps.append(dict(size=k,radius=R[k-1],res=res,check=info,alt=alt))
        if k==PIVOT:
            short=beta
        print('support',R[k-1],res['change'].value[0,PRODUCTS+[F]],flush=True)
    pieces=[]
    for i,p in enumerate([1.,.5]):
        parts=residualize_outer(main,PIVOT,beta[i],short[i],p)
        name=['prediction','retained'][i]
        target=steps[-1]['res'][name].value-steps[PIVOT-1]['res'][name].value
        np.testing.assert_allclose(parts['raw']+parts['inner'],target,atol=1.e-10)
        pieces.append(parts)
    return steps,pieces
