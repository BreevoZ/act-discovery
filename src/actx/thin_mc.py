"""Z35. Compare expected-loss prediction with explicit refits on both halves of each draw."""
from dataclasses import replace
import numpy as np
from scipy.stats import t as student
from . import thin_draw as d,thin_inject as inj

a,t=inj.a,inj.t
NAMES=list(a.NAMES)+inj.NAMES
P,F=d.P,d.F
MODELS=['base','short']


def join(x,y):
    return np.concatenate([x,y],axis=-1)


def combine(real,sim):
    q=real.problem
    r=sim.problem
    return replace(real,problem=replace(q,**{k:join(getattr(q,k),getattr(r,k))
                           for k in ['xy','power','observed','centered']}))


def pick(key):
    keep=d.FEATURES.T@t.f.design(t.f.SPECS[key][0])
    idx=np.flatnonzero(keep.sum(axis=1))
    np.testing.assert_array_equal(keep,np.eye(P)[:,idx])
    return idx


def slim(j,index):
    n=j.problem
    def trim(a):
        return a[:,index][:,:,index]
    val=replace(n,xy=n.xy[:,index],gram=trim(n.gram),kernel=n.kernel[...,index],
              mean=n.mean[...,index])
    return replace(j,problem=val,shot=trim(j.shot),raw=j.raw[...,index],cov=j.cov[...,index])


def draw_gram(z,draw):
    q,k=divmod(draw,d.B)
    temp=z['diag'][:,q,k]
    u=np.empty((len(temp),P,P))
    u[:,d.I,d.J]=temp
    u[:,d.J,d.I]=temp
    return u,z['mix'][:,q,k],z['signal'][:,q,k]


def direction(z,center,draw):
    """Return one area per row, columns baseline, A, B, AB, with current optical mean."""
    q,k=divmod(draw,d.B)
    idx=np.array([0,3+3*k,4+3*k,5+3*k])
    eps=np.vstack([center,z['t'][:,draw].sum(axis=0)])
    u=z['proj'][:,q]
    sky=z['sky'][:,q]
    def subtract(w):
        return w[:,idx]-eps@w[:,1:3]
    # The following signed template is used only for an independent mask check.
    right=(k+1)%d.B
    return subtract(u[:,:,0]),subtract(u[:,:,1+k]),subtract(u[:,:,1+right]),subtract(sky)


def score(x,b):
    return np.einsum('gi,gif->f',x,b)


def loss(g,xy,b,power):
    return (b*(2.*xy-g@b)).sum(axis=(0,1))/power.sum(axis=0)


def targets(joint):
    """Exact expectations for coefficients minimizing the average training loss."""
    p=joint.problem
    full=t.f.fit(p).beta
    b=t.f.fit(joint.adjust(.5)).beta
    e=joint.raw-joint.cov.sum(axis=1)
    x=p.kernel[:,0]
    left,right=[score(e[:,0,i],b) for i in [0,1]]
    base=score(x,full)
    ind=score(x,b)
    pred=ind+left+right
    known=dict(observed=p.observed[:,0].sum(axis=0),anchor=left,neighbor=right,
              independent=ind,rotated=ind,shared=pred,disjoint=ind-left-right,
              residual=p.observed[:,0].sum(axis=0)-pred,change=pred-base,
              gain=loss(p.gram+joint.shot,p.xy,b,p.power),
              self_power=(b*(joint.shot@b)).sum(axis=(0,1))/p.power.sum(axis=0))
    return b,base,known


def one_draw(joint,idx,z,center,draw,star,base):
    """A and B are separately identified by the odd optical part times the odd template."""
    p=joint.problem
    u,v,w,sky=direction(z,center,draw)
    uu=u[...,idx]
    vv=v[...,idx]
    ww=w[...,idx]
    np.testing.assert_allclose(uu[:,0],p.kernel[:,0],atol=5.e-10)
    np.testing.assert_allclose(sky[:,0],p.observed[:,0,:F],atol=5.e-10)
    coeff=inj.templates()
    diag,mix,rhs=draw_gram(z,draw)
    right=join(rhs,mix@coeff)[:,idx]
    cross=mix[:,idx][:,:,idx]
    same=diag[:,idx][:,:,idx]
    cross=cross+cross.transpose(0,2,1)
    for sign in [-1,1]:
        def collect(v):
            return v[:,0]+v[:,3]+sign*(v[:,1]+v[:,2])
        truth=join(collect(sky),collect(u)@coeff).sum(axis=0)
        gram=p.gram+same+sign*cross
        xy=p.xy+sign*right
        fit=t.f.fit(replace(p,gram=gram,xy=xy)).beta
        x=collect(uu)
        delta=sign*collect(vv)
        shared=score(x+delta,star)
        refit=score(x+delta,fit)
        gain=loss(gram,xy,star,p.power)
        fitted=loss(gram,xy,fit,p.power)
        yield sign,dict(observed=truth,anchor=score(vv[:,1],star),neighbor=score(vv[:,2],star),
             independent=score(x,star),rotated=score(x+sign*collect(ww),star),
             shared=shared,disjoint=score(x-delta,star),residual=truth-shared,change=shared-base,
             gain=gain,self_power=(star*(same@star)).sum(axis=(0,1))/p.power.sum(axis=0),
             fit_shared=refit,fit_difference=refit-shared,fit_change=refit-base,
             fit_gain=fitted,fit_gain_difference=fitted-gain)


def tables(full,center,z):
    for key in MODELS:
        idx=pick(key)
        joint=slim(full,idx)
        star,base,known=targets(joint)
        draws={}
        for j in range(d.D):
            for sign,v in one_draw(joint,idx,z,center,j,star,base):
                for term,row in v.items():
                    if term=='rotated' and j%2:
                        continue
                    draws.setdefault(term,[]).append(row)
                    for i,field in enumerate(NAMES):
                        yield 'draws',dict(model=key,draw=j,half=sign,field=field,
                              term=term,value=row[i])
        for term,row in draws.items():
            split=np.asarray(row).reshape(-1,2,len(NAMES))
            pairs=split.mean(axis=1)
            n=len(pairs)
            mcse=pairs.std(axis=0,ddof=1)/np.sqrt(n)
            if mcse.min()<=0.:
                raise ArithmeticError('degenerate draw variance')
            for j,field in enumerate(NAMES):
                val=pairs[:,j].mean()
                item=dict(model=key,term=term,field=field,pairs=n,value=val,
                    mcse=mcse[j],pair_min=pairs[:,j].min(),pair_max=pairs[:,j].max(),
                    draw_std=split[:,:,j].std(ddof=1),half_min=split[:,:,j].min(),
                    half_max=split[:,:,j].max())
                if term in known:
                    target=known[term][j]
                    stat=(val-target)/mcse[j]
                    yield 'check',dict(**item,analytic=target,error=val-target,
                           t=stat,two=2.*student.sf(abs(stat),n-1))
                else:
                    yield 'refit',item
                if field=='y4' and term in ('change','fit_change','fit_difference'):
                    print(key,term,val,mcse[j],flush=True)


def run():
    ref,z=d.collect()
    other,summary=t.m.collect()
    np.testing.assert_array_equal(ref.blocks,other.blocks)
    real=t.prepare(other,summary)
    full=combine(real,t.injection(real,inj.templates()))
    center=ref.center[0]@d.k.BASIS
    batch={k:[] for k in ['check','draws','refit','audit']}
    for i,b in enumerate(ref.blocks):
        e=z['checks'][i]
        batch['audit'].append(dict(block=b,source=z['size'][i],
             role_error=e[0],centering_error=e[1],training_error=e[2],
             column_error=e[3],sky_error=e[4]))
    for name,row in tables(full,center,z):
        batch[name].append(row)
    a.finish(batch,'thin_mc_')


if __name__=='__main__':
    run()
