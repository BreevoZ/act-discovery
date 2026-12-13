"""Z30c. Balance continuous observational and radial differences within native areas."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from . import radius_balance as b,absorbed_logit as logistic
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

s,c,d,k,r,rc,cell,p=b.s,b.c,b.d,b.k,b.r,b.rc,b.cell,b.p
BASE=rc.FOLDER/'depth'
MODELS=['environment','radial','both','joint']
EXTRA=['v8_square','v12_square','v16_square']
FEATURES=b.FEATURES+EXTRA
V=[12,13,14]
JOINT=V+[9,10,11,15,0,3,4,7,8,2,17,1,18,19,20]
AUDIT=['steps','resid','peak','tiny','cells','imbalance','delta']


def features(tab,t):
    x=b.describe(tab,t)
    return np.column_stack([x,(x[:,V]-.5)**2])


def calibrate(real,x,case,block):
    strata=b.strata(x)
    if case=='environment':
        w,num=b.balance(strata,real,np.ones(len(real),bool),case,block)
        return w,np.array([0.,0.,0.,0.,num,0.,0.])
    if case not in MODELS:
        raise ValueError('calibration')
    design=x[:,JOINT if case=='joint' else V]
    code=np.zeros(len(real),int) if case=='radial' else strata
    w,record=logistic.overlap(code,real,design)
    if w.sum()>0.:
        check=abs(np.bincount(code,weights=w*(2.*real-1.))).max()
        if check>1.e-7:
            raise ArithmeticError(('calibration strata',block,case,check))
    return w,np.array([record[k] for k in AUDIT])


def blank(block):
    n=len(MODELS)
    return dict(block=block,size=np.zeros((n,2),int),eligible=np.zeros((n,2),int),
          norms=np.zeros((n,2,2)),rank=np.zeros((n,2,3),int),power=np.zeros((n,2,3)),
          stats=np.zeros((n,2,len(FEATURES))),info=np.zeros((n,len(AUDIT))),
          matrix=np.zeros((n,2,len(p.FILTERS),len(p.FIELDS),3,3)))


def fit(block,tab,t,x,sky):
    ans=blank(block)
    real=tab.id.values>=0
    z=features(tab,t)
    for j,case in enumerate(MODELS):
        try:
            w,info=calibrate(real,z,case,block)
        except ArithmeticError as exc:
            raise ArithmeticError(('calibrate',block,case)) from exc
        ans['info'][j]=info
        groups=[np.flatnonzero(f&(w>0.)) for f in [real,~real]]
        ans['eligible'][j]=list(map(len,groups))
        if min(map(len,groups))<c.MIN:
            continue
        for i,idx in enumerate(groups):
            weights=w[idx]
            net,power,rank=b.projection(tab.iloc[idx],t[idx],x[idx],weights)
            np.testing.assert_allclose(net.sum(axis=0),0.,atol=2.e-7)
            np.testing.assert_allclose((net*x[idx,:,0]).sum(axis=0),power,rtol=2.e-9,atol=2.e-7)
            ans['size'][j,i]=len(idx)
            ans['norms'][j,i]=weights.sum(),weights@weights
            ans['rank'][j,i]=rank
            ans['power'][j,i]=power
            ans['stats'][j,i]=weights@z[idx]
            ans['matrix'][j,i]=(net.T@sky[idx].reshape(len(idx),-1)).reshape(
                3,len(p.FILTERS),len(p.FIELDS),3).transpose(1,2,0,3)
        if case!='environment':
            left,right=ans['stats'][j]/ans['norms'][j,:,0,None]
            cols=JOINT if case=='joint' else V
            np.testing.assert_allclose(left[cols],right[cols],rtol=0.,atol=1.e-6)
    return ans


def observed(inputs,xy,cat,tree,grid,actual,by,random,synthetic,block):
    galaxies,stats=actual
    idx=by[block]
    fake=random.iloc[synthetic[block]]
    keep,t=p.geometry(fake,grid)
    columns=['id','kind','chi','ra','dec','weight','z']
    a=pd.concat([galaxies.iloc[idx][columns],fake.iloc[keep][columns]],ignore_index=True)
    z=np.concatenate([stats[idx],t],axis=0)
    patch=cell.prepare(inputs,a.ra.values,a.dec.values,a.chi.values,xy)
    band=cell.rings(patch.measure())
    use=s.fraction(band)>=.8
    a=a.iloc[use].reset_index(drop=True)
    t=z[use]
    band=band[use]
    x=c.evaluate(t.reshape(-1,9)).reshape(len(t),3,3)
    labels=r.catalog(a,tree,cat.z)
    y=np.concatenate([band[...,3:8]/band[...,1:2],band[...,1:2]/band[...,0:1],labels],axis=-1)
    return a,t,x,k.filters(y)


def check(z,previous,idx):
    if not all(np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('nonfinite area')
    np.testing.assert_array_equal(z['block'],previous['block'][idx])
    np.testing.assert_array_equal(z['size'],np.where(
            (z['eligible'].min(axis=-1)>=c.MIN)[:,:,None],z['eligible'],0))
    np.testing.assert_allclose(z['norms'][:,:,0,0],z['norms'][:,:,1,0],atol=1.e-9)
    j=b.SELECTIONS.index('environment')
    for name in ['size','eligible','norms','matrix','power','rank']:
        np.testing.assert_allclose(z[name][:,0],previous[name][idx,j],rtol=1.e-9,atol=1.e-8)
    np.testing.assert_allclose(z['stats'][:,0,:,:len(b.FEATURES)],previous['balance'][idx,j,:,0],
                               rtol=1.e-10,atol=1.e-8)


def collect(read_only=False):
    start=monotonic()
    prev=b.collect(read_only=True)
    blocks=prev['block']
    cat=d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(b.__file__),Path(logistic.__file__),Path(p.__file__),
                Path(p.r.m.__file__),*[p.version(phase,blocks,cat) for phase in rc.PARTS],
                prev['matrix'],prev['balance'],MODELS,JOINT,V,c.MIN)
    paths=[BASE/f'{q:04d}.npz' for q in range(0,len(blocks),p.BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run radius_depth first')
        s.verify()
        cell.native()
        c.native()
        c.ss.native()
    data=None
    subsets=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(paths):
            index=slice(i*p.BATCH,(i+1)*p.BATCH)
            group=blocks[index]
            def build():
                nonlocal data
                if data is None:
                    _,_,tab,t,_=d.populations('lrg')
                    data=b.prepare(inputs,cat,tab,t,blocks)
                    del tab,t
                def job(block):
                    return fit(block,*observed(inputs,*data,block))
                z=stack(list(pool.map(job,group)))
                check(z,prev,index)
                nsteps=z['info'][...,0].max()
                print('depth',group[-1],(i+1)*p.BATCH if len(group)==p.BATCH else len(blocks),
                         'max steps',nsteps,round(monotonic()-start,1),flush=True)
                return z
            subsets.append(cached(path,signature(stamp,group),build))
    z={key:np.concatenate([part[key] for part in subsets]) for key in subsets[0]}
    check(z,prev,slice(None))
    return z


if __name__=='__main__':
    z=collect()
    print(z['size'].sum(axis=0),z['info'].max(axis=0))
