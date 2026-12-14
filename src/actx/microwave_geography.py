"""Z53b. Learn sky change points from slopes and test predictions in held-out regions."""
import hashlib
import numpy as np
import pandas as pd
from . import microwave_boundary as b

a=b.f.a
K=5
MODELS=['sign','smooth','fixed','additive','smooth_fixed','learned']


def fold_ids(block):
    return np.array([int.from_bytes(hashlib.sha256(('z53-'+str(int(x))).encode()).digest()[:4],
                                   'little')%K for x in block])


def coordinate(t,key):
    if key=='x':
        return (t.ra.values+60.)%360.-60.
    return t.dec.values


def design(u,s,key):
    ones=np.ones(len(u))
    if key=='x':
        p=np.deg2rad(u)
        smooth=[np.sin(p),np.cos(p)]
        zone=(u>=10.)&(u<180.)
    else:
        p=u/60.
        smooth=[p,p*p]
        zone=u< -5.
    basic=np.column_stack([ones,s])
    full=np.column_stack([basic,zone,s*zone])
    return dict(sign=basic,smooth=np.column_stack([basic,*smooth]),fixed=full,
            additive=full[:,:3],smooth_fixed=np.column_stack([full,*smooth]))


def totals(z,subset,delete=True):
    """Total of selected cells, with the first row complete and the rest deleting one."""
    x=z*subset.reshape((-1,)+(1,)*(z.ndim-1))
    out=x.sum(axis=0,keepdims=True)
    return np.concatenate([out,out-x]) if delete else out


def moments(x,y,j):
    """Cell-level cross products including the observed outcome as the last column."""
    z=np.column_stack([x,y])
    table=np.zeros((j.max()+1,z.shape[1],z.shape[1]))
    np.add.at(table,j,z[:,:,None]*z[:,None,:])
    return table


def linear_error(train,test):
    beta=np.linalg.solve(train[:,:-1,:-1],train[:,:-1,-1:])
    w=np.column_stack([beta[:,:,0],-np.ones(len(beta))])
    return np.einsum('bi,bij,bj->b',w,test,w)


def candidates(key):
    if key=='x':
        left=np.arange(-30,51)
        right=np.arange(140,221)
    elif key=='y':
        left=np.array([-90])
        right=np.arange(-30,11)
    else:
        raise ValueError(key)
    limits=np.r_[left,right]
    i,k=np.meshgrid(np.arange(len(left)),np.arange(len(right))+len(left),indexing='ij')
    return limits,i.ravel(),k.ravel()


def sorted_sums(u,s,y,j,key):
    """Count, sum and sum of squares for each sign below each proposed edge."""
    limits=candidates(key)[0]
    pos=np.searchsorted(limits,u,side='right')
    z=np.zeros((j.max()+1,len(limits)+1,2,3))
    np.add.at(z,(j,pos,(s>0).astype(int)),np.column_stack([np.ones(len(u)),y,y**2]))
    return z.cumsum(axis=1)


def optimize(train,key):
    edges,i,k=candidates(key)
    total=train[:,-1:,:,:2]
    inside=train[:,k,:,:2]-train[:,i,:,:2]
    score=0.
    ok=True
    for t in [inside,total-inside]:
        n,z=t[...,0],t[...,1]
        score=score+np.sum(z**2/np.maximum(1.,n),axis=2)
        ok=ok&(n>0.).all(axis=2)
    if (~ok.any(axis=1)).any():
        raise ValueError('step support')
    win=np.where(ok,score,-np.inf).argmax(axis=1)
    return i[win],k[win],score


def step_error(train,test,key):
    rows=np.arange(len(train))
    i,k,_=optimize(train,key)
    a1=train[rows,k]-train[rows,i]
    a2=test[rows,k]-test[rows,i]
    error=np.zeros(len(train))
    for v,z in [(a1,a2),(train[:,-1]-a1,test[:,-1]-a2)]:
        avg=v[:,:,1]/v[:,:,0]
        error+=np.sum(z[:,:,2]-2.*avg*z[:,:,1]+avg**2*z[:,:,0],axis=1)
    l=candidates(key)[0]
    return error,np.column_stack([l[i],l[k]])


def crossvalidate(u,s,y,cell,key,delete=True):
    """Group splits are fixed under deletion. Refit the boundaries in every training set."""
    code,j,n=np.unique(cell,return_inverse=True,return_counts=True)
    fold=fold_ids(code)
    if len(np.unique(fold))!=K:
        raise ValueError('fold support')
    z=sorted_sums(u,s,y,j,key)
    cross={k:moments(x,y,j) for k,x in design(u,s,key).items()}
    splits=[]
    losses=[]
    cuts=[]
    for i in range(K):
        test=fold==i
        def pair(arr):
            return totals(arr,~test,delete),totals(arr,test,delete)
        err=[linear_error(*pair(tab)) for tab in cross.values()]
        train,hold=pair(z)
        # Bound memory in the two-dimensional search.
        grid=[step_error(train[q:q+32],hold[q:q+32],key) for q in range(0,len(train),32)]
        err.append(np.concatenate([k[0] for k in grid]))
        bounds=np.concatenate([k[1] for k in grid])
        cuts.append(bounds[0])
        splits.append(n[test].sum())
        losses.append(np.column_stack(err))
    losses=np.array(losses)
    if not np.isfinite(losses).all() or losses.min()< -1.e-6:
        raise ArithmeticError('fold error')
    den=totals(n,np.ones(len(code),bool),delete)
    return losses.sum(axis=0)/den[:,None],losses[:,0]/np.array(splits)[:,None],np.array(cuts),z


def fit_profile(out,base,z,key):
    table=z.sum(axis=0,keepdims=True)
    ix,iy,scores=optimize(table,key)
    limits,i,k=candidates(key)
    best=scores.max()
    for side,idx in [('left',i),('right',k)]:
        if len(np.unique(idx))==1:
            continue
        for value in np.unique(idx):
            selected=scores[0,idx==value].max()
            out['profile'].append(dict(**base,end=side,cut=limits[value],
                    extra_sse=best-selected,is_best=int(selected==best)))
    out['cuts'].append(dict(**base,fold='all',left=limits[ix[0]],right=limits[iy[0]]))


def assess(out,t,group,key,m):
    u=coordinate(t,key)
    s=t['s'+key].values
    y=t[key+'_'+m].values
    cell=t.cell.values
    delete=m=='tsznull'
    cost,fold,cuts,z=crossvalidate(u,s,y,cell,key,delete)
    base=dict(group=group,axis=key,map=m,regions=len(z),fields=len(t))
    fit_profile(out,base,z,key)
    for i,pair in enumerate(cuts):
        out['cuts'].append(dict(**base,fold=str(i),left=pair[0],right=pair[1]))
    for i,name in enumerate(MODELS):
        diff=cost[:,0]-cost[:,i]
        gain=fold[:,0]-fold[:,i]
        row=dict(**base,model=name,mse=cost[0,i],gain=diff[0],
                 fraction=diff[0]/cost[0,0],positive=(gain>0.).sum(),
                 min_fold=gain.min(),max_fold=gain.max())
        if delete:
            se=diff[1:].std()*np.sqrt(len(z)-1.)
            row.update(se=se,loo_low=diff[1:].min(),loo_high=diff[1:].max())
            for k,label in enumerate(['sign','smooth','fixed']):
                delta=cost[:,k]-cost[:,i]
                row[label+'_gain']=delta[0]
                row[label+'_se']=delta[1:].std()*np.sqrt(len(z)-1.)
        out['prediction'].append(row)


def strips(out,t,group,key):
    u=coordinate(t,key)
    if key=='x':
        u=(u+180.)%360.-180.
    width=10 if key=='x' else 2
    strip=np.floor(u/width)
    s=t['s'+key].values
    y=t[key+'_tsznull'].values
    for slot in np.unique(strip):
        sel=strip==slot
        v=s[sel]
        z=b.windows(y[sel,None],np.eye(2)[(v>0).astype(int)],t.cell.values[sel])
        if z is None:
            continue
        code,n,means=z
        z=means[:,:,0].mean(axis=1)
        out['strips'].append(dict(group=group,axis=key,coordinate=(slot+.5)*width,fields=sel.sum(),
            regions=len(code),n0=(v>0).sum(),n2=(v<0).sum(),imbalance=v.mean(),
            mean0=means[0,1,0],mean2=means[0,0,0],value=z[0],
            se=z[1:].std()*np.sqrt(len(code)-1.)))


def run():
    t=b.records()
    out={k:[] for k in ['strips','prediction','profile','cuts']}
    for idx,group in enumerate(b.GROUP[:2]):
        d=t[t.hit==idx]
        for key in ['x','y']:
            strips(out,d,group,key)
            for m in b.MAPS:
                assess(out,d,group,key,m)
    for label,rows in out.items():
        a.h.write('geography_'+label,rows)
    for label in ['cuts','prediction']:
        v=pd.DataFrame(out[label])
        print(v[v['map']=='tsznull'].round(4).to_string(index=False))


if __name__=='__main__':
    run()
