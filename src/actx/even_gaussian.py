"""Z24d. Independent models for finite-region inference and sensitivity to group symmetry."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_sign as s
from .compact import signature,write_csv
from .pair_reference import cached
from .inference import group_sum,holm

BASE=s.off.d.d.BASE/'simulation'
OUT=s.OUT
TRIALS=1536
SIGNS=511
SEED=418913
METHODS=['fixed','refit','raw','bonferroni']
DIMENSIONS=[1,4,16,160,512,1536]


def floor(m,p):
    """Exact minimum size implied by the deterministic ceiling under iid normals."""
    if min(m,p)<=0 or m<3:
        raise ValueError('dimensions')
    prob=2.*student.sf(np.sqrt(m-1.),m-1)
    return -np.expm1(p*np.log1p(-prob))


def position(block):
    dec=(block//1000+.5)*6.-90.
    cols=np.maximum(1,np.rint(60.*np.cos(np.deg2rad(dec))))
    ra=360.*((block%1000)+.5)/cols
    return np.column_stack([ra,dec])


def split(block,weights,groups):
    if (block.ndim!=1 or len(block)<groups or groups<=0 or (groups&(groups-1))
            or len(np.unique(block))!=len(block) or weights.shape!=block.shape or
            (weights<0.).any() or not weights.sum()>0.):
        raise ValueError('power-of-two partition')
    labels=np.zeros(len(block),int)
    pos=position(block)
    def visit(ix,k,tag):
        if k==1:
            labels[ix]=tag
            return
        ra,dec=pos[ix].T
        order=np.sort(ra)
        gap=np.diff(np.r_[order,order[0]+360.])
        start=order[(np.argmax(gap)+1)%len(order)]
        x=((ra-start)%360.)*np.cos(np.deg2rad(dec.mean()))
        coord=x if np.ptp(x)>np.ptp(dec) else dec
        seq=ix[np.lexsort((block[ix],coord))]
        v=weights[seq]
        possible=np.arange(k//2,len(ix)-k//2+1)
        cut=possible[np.argmin(abs(np.cumsum(v)[possible-1]-.5*v.sum()))]
        visit(seq[:cut],k//2,tag)
        visit(seq[cut:],k//2,tag+k//2)
    visit(np.arange(len(block)),groups,0)
    return labels


def reassign(data,y,x):
    b=data['block']
    avg=(x/x.sum(axis=0)).mean(axis=1)
    ids=split(b,avg,16)
    pos=position(b)
    cells=pd.DataFrame(dict(block=b,ra=pos[:,0],dec=pos[:,1],weight=avg,balanced=ids,
                           original=s.off.merge_blocks(b,36.,0.)))
    f=s.Family(group_sum(y,ids),group_sum(x,ids))
    old=s.grid(b,y,x,36.,0.)
    obs=[]
    for name,fam in [('original',old),('balanced',f)]:
        t,u=fam.stats(np.ones((1,fam.m)))
        sim=s.orbit(fam)
        obs.append(dict(case=name,groups=fam.m,median_effective=np.median(1./fam.dd),peak=fam.d.max(),
                 max_t=abs(t).max(),max_raw=abs(u).max(),t_p=s.tail(sim['t'],abs(t).max(),True),
                 raw_p=s.tail(sim['raw'],abs(u).max(),True),t95=np.quantile(sim['t'],.95),
                 above_cap=(sim['t']>np.sqrt(fam.n.max()-1.)).mean()))
    return ids,cells,pd.DataFrame(obs),f


def central(block,ids):
    from . import even_sign_central as c
    (b,y,x,names),_=c.reference('Z24')
    np.testing.assert_array_equal(b,block)
    rows=[]
    for label,h in [('original',s.off.merge_blocks(b,36.,0.)),('balanced',ids)]:
        fam=s.Family(group_sum(y,h),group_sum(x,h))
        (t,raw),(tp,rp),exact,count=c.directional(fam,65535,SEED)
        if not exact:
            raise ValueError('expected full enumeration')
        for j,(_,field,rad) in enumerate(names):
            rows.append(dict(case=label,draws=count,field=field,radius=rad,groups=fam.m,
                     effective=1./fam.dd[j],peak=fam.d[:,j].max(),t=t[j],raw=raw[j],
                     refit=tp[j],numerator=rp[j],refit_adjusted=holm(tp)[j],raw_adjusted=holm(rp)[j]))
    return pd.DataFrame(rows)


def designs(y,x,b,f):
    empirical={w:s.grid(b,y,x,w,0.).d for w in (6.,18.,36.)}
    z=y/np.linalg.norm(y,axis=0)
    corr=z.T@z
    v,u=np.linalg.eigh(corr)
    if v.min()< -1.e-8:
        raise ValueError('template correlation')
    # A symmetric square root also permits paired independent Gaussian experiments.
    root=(u*np.sqrt(np.maximum(v,0.)))@u.T
    np.testing.assert_allclose(root.T@root,corr,atol=1.e-8)
    p=len(corr)
    for n,k in [(16,1),(16,16),(16,p),(43,p),(216,p)]:
        yield f'equal_{n}_{k}',np.full((n,k),1./n),None,'normal',0.
    yield 'equal_corr',np.full((16,p),1./16),root,'normal',0.
    yield 'weights_only',empirical[36.],None,'normal',0.
    for width,d in empirical.items():
        yield f'sky_{int(width)}',d,root,'normal',0.
    yield 'balanced',f.d,root,'normal',0.
    yield 'skew',empirical[36.],root,'skew',0.
    exposure=np.broadcast_to(empirical[36.].mean(axis=1)[:,None],(16,p))
    for assumed in [0.,.5,1.,1.5]:
        yield f'shared_{assumed:g}',exposure,root,'shared',assumed


def whiten(y,d,assumed):
    """For scores sqrt(d) z + d U, whiten an assumed SD ratio for the coherent term."""
    c=1./np.sqrt(1.+assumed**2)
    return y-(1.-c)*d*y.sum(axis=0),c*d


def draw(values,d,root,model,assumed):
    z=values if root is None else values@root
    if model=='skew':
        z=(z*z-1.)/np.sqrt(2.)
    y=np.sqrt(d)*z[:-1]
    if model=='shared':
        return whiten(y+d*z[-1],d,assumed)
    if model not in ['normal','skew']:
        raise ValueError('noise law')
    return y,d


def one(y,d,w):
    fam=s.Family(y,d)
    t,u=fam.stats(np.ones((1,fam.m)))
    tmax=abs(t).max()
    umax=abs(u).max()
    tt,uu=fam.stats(w)
    q=np.column_stack([abs(w@fam.centered(np.ones(fam.m))).max(axis=1),
                       abs(tt).max(axis=1),abs(uu).max(axis=1)])
    if q[:,0].max()>np.sqrt(fam.n.max()-1.)+1.e-10:
        raise ArithmeticError('deterministic ceiling')
    cutoff=np.quantile(q,.95,axis=0)
    obs=np.array([tmax,tmax,umax])
    pv=(1.+(q>=obs-1.e-10).sum(axis=0))/(len(q)+1.)
    bonf=min(1.,(2.*fam.p*student.sf(abs(t[0]),fam.n-1)).min())
    return np.r_[obs,cutoff,pv,bonf]


def generate(d,root,model,assumed,trials=TRIALS,boot=SIGNS):
    m,p=d.shape
    np.testing.assert_allclose(d.sum(axis=0),1.)
    # Same group and test count share standard-normal and multiplier draws.
    rng=np.random.default_rng([SEED,m,p])
    a=[]
    for _ in range(trials):
        y,x=draw(rng.standard_normal((m+1,p)),d,root,model,assumed)
        w=2.*rng.integers(0,2,(boot,m),dtype=np.int8)-1.
        a.append(one(y,x,w))
    return dict(results=np.array(a))


def measure(name,d,root,model,assumed,results):
    m,p=d.shape
    n=(d>0.).sum(axis=0)
    pv=results[:,6:]
    equal=np.allclose(d,1./m)
    if equal and not np.array_equal(pv[:,1],pv[:,2]):
        raise ArithmeticError('equal weights have monotone sign tests')
    base=floor(m,p) if equal and root is None else np.nan
    above=(results[:,0]>np.sqrt(n.max()-1.)).mean()
    for j,label in enumerate(METHODS):
        reject=(pv[:,j]<=.05).mean()
        yield dict(case=name,law=model,correlated=root is not None,assumed=assumed,method=label,
                   groups=m,active=n.min(),tests=p,trials=len(pv),signs=SIGNS,
                   effective=np.median(1./np.sum(d*d,axis=0)),peak=d.max(),
                   floor=base,above_cap=above,rate=reject,mc=np.sqrt(reject*(1.-reject)/len(pv)),
                   below_01=(pv[:,j]<=.01).mean(),q95=np.quantile(results[:,j if j<3 else 0],.95),
                   median_cutoff=np.median(results[:,3+j]) if j<3 else np.nan)


def run():
    start=monotonic()
    data=s.off.d.collect()
    y,d,_=s.controls(data)
    block=data['block']
    ids,cells,obs,f=reassign(data,y,d)
    center=central(block,ids)
    print(obs.round(4).to_string(index=False),flush=True)
    print(center[center.radius==1.5].round(4).to_string(index=False),flush=True)
    prob=pd.DataFrame([dict(groups=m,tests=p,cap=np.sqrt(m-1.),floor=floor(m,p))
           for m in list(range(8,65))+[140,216,228] for p in DIMENSIONS])
    records=[]
    for name,x,r,model,assumed in designs(y,d,block,f):
        key=signature(Path(__file__),Path(s.__file__),x,r if r is not None else 'identity',
                      name,model,assumed,SEED,TRIALS,SIGNS)
        z=cached(BASE/f'{name}.npz',key,lambda:generate(x,r,model,assumed))
        result=list(measure(name,x,r,model,assumed,z['results']))
        print('rates',name,*[round(v['rate'],4) for v in result],round(monotonic()-start,1),flush=True)
        records.extend(result)
    for name,tab in [('grids',cells),('controls',obs),('central',center),('floor',prob),
                     ('simulation',pd.DataFrame(records))]:
        write_csv(OUT/f'even_gaussian_{name}.csv',tab)


if __name__=='__main__':
    run()
