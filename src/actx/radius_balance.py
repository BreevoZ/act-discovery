"""Z30b. Matched optical populations and an unbiased-in-iid-strata covariance check."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import random_radius as p
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

s,c,d,k,r,rc,cell=p.s,p.c,p.d,p.k,p.r,p.rc,p.cell
SEED=930171
BASE=rc.FOLDER/'balance'
SELECTIONS=['area','environment','fine','zero','matched','cov_environment','cov_fine',
            'strict','strict_env','pristine']
SAMPLES=['galaxy','random']
FEATURES=['z','tile3','weight','core','n8','n12','n16','mid','outer','u8','u12','u16',
          'v8','v12','v16','u8_square','high_n','mean_neighbor_weight']


def describe(tab,t):
    n=t[:,:,0]
    return np.column_stack([tab.z.values,tab.kind.values%10>=3,tab.weight.values,t[:,0,6],n,
        np.diff(n,axis=1),t[:,:,1:3].transpose(0,2,1).reshape(len(tab),6),
        (t[:,0,1]-.5)**2,n[:,0]>=12,t[:,0,8]/n[:,0]])


def strata(values,fine=False):
    """Mixed-radix code. Nonoverlapping strata on ordered finite features."""
    z,tile,_,core,n,_,_,mid,outer,u=values.T[:10]
    if not np.isfinite(values).all() or (n<3).any() or (mid<0).any() or (outer<0).any():
        raise ValueError('invalid balancing features')
    code=np.searchsorted([.55,.7,.85],z,side='right')
    code=3*code+np.clip(core.astype(int),0,2)
    code=10*code+np.clip(n.astype(int)-3,0,9)
    for a in [mid,outer]:
        code=4*code+np.searchsorted([3,6,10],a,side='right')
    if fine:
        code=3*code+np.searchsorted([.4,.6],u,side='right')
        code=2*code+tile.astype(int)
    return code


def matched(indices,code,limit,rng):
    order=indices[rng.permutation(len(indices))]
    order=order[np.argsort(code[order],kind='stable')]
    cell=code[order]
    start=np.r_[0,np.flatnonzero(np.diff(cell))+1]
    no=np.arange(len(order))-np.repeat(start,np.diff(np.r_[start,len(order)]))
    return order[no<limit[cell]]


def balance(code,real,sel,method,block):
    use=np.flatnonzero(sel)
    groups=code.max()+1
    real_ids=use[real[use]]
    fake_ids=use[~real[use]]
    sizes=np.array([np.bincount(code[i],minlength=groups) for i in [real_ids,fake_ids]])
    least=sizes.min(axis=0)
    out=np.zeros(len(real))
    if method=='matched':
        rng=np.random.default_rng([SEED,int(block)])
        for idx in [real_ids,fake_ids]:
            if len(idx):
                out[matched(idx,code,least,rng)]=1.
        target=least
    else:
        ok=least>=(2 if method.startswith('cov_') else 1)
        target=np.zeros(groups)
        target[ok]=np.prod(sizes[:,ok].astype(float),axis=0)/sizes[:,ok].sum(axis=0)
        for s,idx in enumerate([real_ids,fake_ids]):
            a=code[idx]
            out[idx]=target[a]/sizes[s,a]
    for ids in [real_ids,fake_ids]:
        np.testing.assert_allclose(np.bincount(code[ids],weights=out[ids],minlength=groups),
                                   target,rtol=1.e-10,atol=2.e-10)
    return out,np.count_nonzero(target)


def covariance(code,x,w):
    """Scores for matrix product net.T @ y, normalized by w.sum()."""
    _,idx,n=np.unique(code,return_inverse=True,return_counts=True)
    idx=idx.ravel()
    if n.min()<2:
        raise ValueError('singleton stratum')
    total=np.stack([np.bincount(idx,weights=v) for v in x.T],axis=1)
    val=x-total[idx]/n[idx,None]
    net=val*(w*n[idx]/(n[idx]-1))[:,None]
    return net,(net*val).sum(axis=0),np.full(3,len(n))


def absorb(code,z,x,w):
    """Absorb discrete indicators with a segmented sum, then project the remaining columns."""
    if w.min()<=0.:
        raise ValueError('positive weights')
    _,idx=np.unique(code,return_inverse=True)
    idx=idx.ravel()
    sw=np.bincount(idx,weights=w)
    a=np.column_stack([z,x])
    center=np.stack([np.bincount(idx,weights=w*col) for col in a.T],axis=1)/sw[:,None]
    root=np.sqrt(w)
    u=root[:,None]*a
    delta=root[:,None]*(a-center[idx])
    selected=np.linalg.norm(delta[:,:-1],axis=0)>1.e-10*np.maximum(1.,np.linalg.norm(u[:,:-1],axis=0))
    if selected.any():
        net,rank=r.remove(delta[:,:-1][:,selected],delta[:,-1])
    else:
        net,rank=delta[:,-1],0
    if rank+len(sw)>=len(x):
        net[:]=0.
    out=net*root
    if abs(np.bincount(idx,weights=out)).max()>2.e-7:
        raise ArithmeticError('unbalanced conditional mean')
    return out,net@net,rank+len(sw)


def projection(tab,t,x,w):
    """Weighted FWL with count/core indicators absorbed before continuous terms."""
    net=np.zeros((len(tab),3))
    rank=np.zeros(3,int)
    power=np.zeros(3)
    for j in range(3):
        y=t[:,j]
        v=x[:,j]
        a=d.design(tab,y,'core')
        z=np.column_stack([a[:,:-5],a[:,-3:],v[:,1:]])
        code=np.unique(y[:,[0,6]],axis=0,return_inverse=True)[1].ravel()
        net[:,j],power[j],rank[j]=absorb(code,z,v[:,0],w)
        np.testing.assert_allclose(net[:,j]@y[:,0],0.,atol=2.e-6)
        np.testing.assert_allclose(net[:,j]@y[:,6],0.,atol=1.e-6)
    return net,power,rank



def blank(block):
    j=len(SELECTIONS)
    return dict(block=block,size=np.zeros((j,2),int),cells=np.zeros(j,int),
        norms=np.zeros((j,2,2)),rank=np.zeros((j,2,3),int),power=np.zeros((j,2,3)),
        balance=np.zeros((j,2,2,len(FEATURES))),matrix=np.zeros((j,2,2,len(p.FIELDS),3,3)),
        eligible=np.zeros((j,2),int))


def measurements(block,tab,t,x,sky,coverage):
    ans=blank(block)
    real=tab.id.values>=0
    values=describe(tab,t)
    coarse=strata(values)
    fine=strata(values,True)
    for j,case in enumerate(SELECTIONS):
        lab=fine if case.endswith('fine') else coarse if case not in ['area','strict','pristine'] else np.zeros(len(t),int)
        use=t[:,0,6]==0 if case=='zero' else np.ones(len(t),bool)
        if case in ['strict','strict_env','pristine']:
            use=coverage>=(.999 if case=='pristine' else .95)
        w,num=balance(lab,real,use,case,block)
        ids=[np.flatnonzero(sel&(w>0.)) for sel in [real,~real]]
        ans['eligible'][j]=list(map(len,ids))
        if min(map(len,ids))<c.MIN:
            continue
        ans['cells'][j]=num
        for i,a in enumerate(ids):
            h=w[a]
            if case.startswith('cov_'):
                net,power,rank=covariance(lab[a],x[a,:,0],h)
            else:
                net,power,rank=projection(tab.iloc[a],t[a],x[a],h)
            np.testing.assert_allclose(net.sum(axis=0),0.,atol=2.e-7)
            np.testing.assert_allclose((net*x[a,:,0]).sum(axis=0),power,
                                       rtol=2.e-9,atol=2.e-7)
            ans['size'][j,i]=len(a)
            ans['norms'][j,i]=h.sum(),h@h
            ans['rank'][j,i]=rank
            ans['power'][j,i]=power
            u=values[a]
            ans['balance'][j,i]=np.stack([h@u,h@(u*u)])
            ans['matrix'][j,i]=(net.T@sky[a].reshape(len(a),-1)).reshape(
                3,2,len(p.FIELDS),3).transpose(1,2,0,3)
        np.testing.assert_allclose(*ans['norms'][j,:,0],atol=1.e-8)
    return ans


def measure(inputs,xy,cat,tree,grid,actual,by,random,synthetic,block):
    aa,stats=actual
    idx=by[block]
    fake=random.iloc[synthetic[block]]
    keep,t=p.geometry(fake,grid)
    columns=['id','kind','chi','ra','dec','weight','z']
    a=pd.concat([aa.iloc[idx][columns],fake.iloc[keep][columns]],ignore_index=True)
    z=np.concatenate([stats[idx],t],axis=0)
    patch=cell.prepare(inputs,a.ra.values,a.dec.values,a.chi.values,xy)
    band=cell.rings(patch.measure())
    coverage=s.fraction(band)
    use=coverage>=.8
    a=a.iloc[use].reset_index(drop=True)
    t=z[use]
    band=band[use]
    x=c.evaluate(t.reshape(-1,9)).reshape(len(t),3,3)
    labels=r.catalog(a,tree,cat.z)
    y=np.concatenate([band[...,3:8]/band[...,1:2],band[...,1:2]/band[...,0:1],labels],axis=-1)
    return measurements(block,a,t,x,k.filters(y),coverage[use])


def prepare(inputs,cat,tab,t,blocks):
    aa,stats,_,_,_=r.prepare('lrg',inputs[0],tab,t)
    parts=[]
    for phase in rc.PARTS:
        rows,_=rc.selected(phase,inputs[0],blocks)
        parts.append(rows[['id','kind','chi','ra','dec','z','block','weight']])
        del rows
    random=pd.concat(parts,ignore_index=True)
    if not random.id.is_unique or (aa.id.values<0).any():
        raise ArithmeticError('center labels')
    grid=p.grids(c.sources('lrg'),random.chi.min())
    return (cell.cluster_xy(inputs[0],cat.xy),cat,cKDTree(cat.xy),grid,(aa,stats),
            aa.groupby('block').indices,random,random.groupby('block').indices)


def verify(z,reference,random):
    if not all(np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('finite regional sums')
    np.testing.assert_array_equal(z['size'][:,0,0],reference['n'])
    np.testing.assert_array_equal(z['size'][:,0,1],random)
    np.testing.assert_array_equal(z['size'],np.where(
        (z['eligible'].min(axis=-1)>=c.MIN)[:,:,None],z['eligible'],0))
    np.testing.assert_allclose(z['norms'][:,:,0,0],z['norms'][:,:,1,0],atol=1.e-9)
    j=SELECTIONS.index('matched')
    np.testing.assert_array_equal(z['size'][:,j,0],z['size'][:,j,1])
    for name in ['matrix','power']:
        factor=reference['n']/z['norms'][:,0,0,0]
        m=z[name][:,0,0]
        np.testing.assert_allclose(reference[name],m*factor.reshape((-1,)+(1,)*(m.ndim-1)),
                                   rtol=1.e-8,atol=2.e-7)
    np.testing.assert_equal(z['balance'][:,SELECTIONS.index('zero'),:,:,3].sum(),0.)
    j=SELECTIONS.index('fine')
    np.testing.assert_allclose(z['balance'][:,j,0,:,1],z['balance'][:,j,1,:,1],atol=2.e-7)


def collect(read_only=False):
    start=monotonic()
    pilot,parent=p.collect('pilot',read_only=True)
    remainder,_=p.collect('complement',read_only=True)
    blocks=parent['block']
    reference=k.from_parent(parent)
    random=pilot['eligible'][:,0]+remainder['eligible'][:,0]
    if random.min()<c.MIN:
        raise ValueError('incomplete area support')
    cat=d.cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(p.__file__),Path(p.r.m.__file__),
             *[p.version(phase,blocks,cat) for phase in rc.PARTS],
             reference['matrix'],random,c.MIN,SEED,SELECTIONS,FEATURES)
    paths=[BASE/f'{i:04d}.npz' for i in range(0,len(blocks),p.BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run radius_balance first')
        s.verify()
        cell.native()
        c.native()
        c.ss.native()
    inputs_ready=None
    subsets=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(paths):
            q=i*p.BATCH
            b=blocks[q:q+p.BATCH]
            def build():
                nonlocal inputs_ready
                if inputs_ready is None:
                    _,_,tab,t,_=d.populations('lrg')
                    inputs_ready=prepare(inputs,cat,tab,t,blocks)
                    del tab,t
                def job(g):
                    return measure(inputs,*inputs_ready,g)
                z=stack(list(pool.map(job,b)))
                verify(z,{name:v[q:q+len(b)] for name,v in reference.items()},random[q:q+len(b)])
                print('balanced',q+len(b),len(blocks),round(monotonic()-start,1),flush=True)
                return z
            subsets.append(cached(path,signature(stamp,b),build))
    z={key:np.concatenate([part[key] for part in subsets]) for key in subsets[0]}
    np.testing.assert_array_equal(z['block'],blocks)
    verify(z,reference,random)
    return z


if __name__=='__main__':
    print(collect()['size'].sum(axis=0))
