"""Z18b. Rematch common-support galaxy pairs using the intact Z1 LRG sky plate."""
from pathlib import Path
import numpy as np
from . import velocity_magnitude_data as v,shift_plate as sp,sky_shifts as sky
from .compact import signature
from .pair_reference import cached

TAG='lrg'
BASE=v.BASE/'offset'
MASKS=['usual','strict']
LABELS=[str(k) for k in sky.RA[1:]]+['near','far']
BANDS=[(slice(1,sky.NEAR),4),(slice(sky.NEAR,None),6)]
NR,NF=len(sp.R),len(sp.FIELDS)


def prepare():
    a,q,b,t,block=v.prepare(TAG)
    foot,clear=sky.load(TAG,a)
    valid=(foot>0)&(clear>0)
    strict=valid&(clear==2)
    np.testing.assert_array_equal(strict[:,0],a.strict.to_numpy(bool))
    use,h,width=v.selection(a,q,'main')
    reference=np.stack([b[:,:2],t[:,:2,2],t[:,:2,0],t[:,:2,1]],axis=-1)
    del b,t,foot,clear
    cube=sp.apertures(TAG,a)
    np.testing.assert_allclose(cube[:,0],reference,rtol=7.e-8,atol=5.e-9)
    if (not valid[:,0].all() or cube.shape!=(len(q),len(sky.RA),NR,NF)
            or list(v.d.RADII[:2])!=sp.R or sp.FIELDS!=['B','Y','T','C']
            or v.FIELDS[:4]!=['B','tsznull','cib4','y4']):
        raise ValueError('plate alignment')
    print('center comparison max abs',abs(cube[:,0]-reference).max(axis=(0,1)),flush=True)
    return block,a.groupby('block').indices,q,h,width,use,cube,valid,strict


def common(z,mask):
    """Indices need valid centers. Averages require the stated minimum coverage."""
    center=mask[:,0]
    for j in range(1,len(sky.RA)):
        take=center&mask[:,j]
        yield take,z[take,j]
    for sl,minimum in BANDS:
        n=mask[:,sl].sum(axis=1)
        take=center&(n>=minimum)
        shifted=np.where(mask[take,sl,None,None],z[take,sl],0.)
        yield take,shifted.sum(axis=1,dtype='f8')/n[take,None,None]


def verify_one(q,h,width,x,matched):
    """Reproduce a multi-channel fit with intercepts from weighted bin means."""
    import pandas as pd
    df=pd.DataFrame(np.column_stack([q,x]))
    means=df.groupby([h,np.floor(abs(q)/width),q>0.])
    a=means.mean().unstack(-1).dropna().sort_index()
    count=means.size().unstack(-1).dropna().sort_index()
    if not a.index.equals(count.index):
        raise AssertionError('missing reference bins')
    diff=(a.xs(True,level=-1,axis=1)-a.xs(False,level=-1,axis=1)).values/2.
    scale=np.sqrt(4./(1./count).sum(axis=1).values)
    indicator=pd.get_dummies(a.index.get_level_values(0),dtype=float).values
    model=np.column_stack((diff[:,0],indicator))*scale[:,None]
    coef,_,rank,_=np.linalg.lstsq(model,diff[:,1:]*scale[:,None],rcond=1.e-11)
    if rank!=model.shape[1]:
        raise ArithmeticError('unidentified verification slope')
    np.testing.assert_allclose(matched.matched@x/matched.exposure,coef[0],rtol=1.e-9,atol=1.e-10)


def reduce_cell(q,h,width,z,valid,strict,verify=False):
    if (not np.array_equal(np.isfinite(z),np.broadcast_to(valid[:,:,None,None],z.shape))
            or not valid[:,0].all() or (strict&~valid).any() or (q==0.).any()):
        raise ValueError('invalid support')
    shape=(len(MASKS),len(LABELS))
    count=np.zeros(shape+(3,),int)
    den=np.zeros(shape)
    total=np.zeros(shape+(2,NR,NF))
    for m,mask in enumerate((valid,strict)):
        for j,(take,y) in enumerate(common(z,mask)):
            if not take.any():
                continue
            fit=v.m.match(q[take],h[take],width)
            data=np.stack([z[take,0],y],axis=1).reshape(len(y),-1).astype('f8')
            total[m,j]=(fit.matched@data).reshape(2,NR,NF)
            count[m,j]=take.sum(),fit.matched_n,fit.used_n
            den[m,j]=fit.exposure
            if verify and fit.exposure>0. and LABELS[j] in ('-18','near','far'):
                verify_one(q[take],h[take],width,data,fit)
    return dict(count=count,den=den,total=total)


def build(data):
    block,by,q,h,width,use,cube,valid,strict=data
    rows=[]
    for i,k in enumerate(block):
        ids=by[k]
        j=ids[use[ids]]
        rows.append(reduce_cell(q[j],h[j],width,cube[j],valid[j],strict[j],verify=i%50==0))
        if (i+1)%36==0:
            print(i+1,'regions checked',flush=True)
    result={k:np.stack([r[k] for r in rows]) for k in rows[0]}
    for m,mask in enumerate((valid,strict)):
        expected=(mask[:,1:]&mask[:,:1]&use[:,None]).sum(axis=0)
        np.testing.assert_array_equal(result['count'][:,m,:-2,0].sum(axis=0),expected)
    return dict(block=block,**result)


def collect():
    key=signature(v.d.key(TAG),*[Path(m.__file__) for m in (v,v.m,sp,sky)],Path(__file__),
                  sp.path(TAG),sky.filename(TAG),sky.RA,sp.R,sp.FIELDS,LABELS,BANDS,MASKS)
    return cached(BASE/'lrg.npz',key,lambda:build(prepare()))


if __name__=='__main__':
    print(collect()['den'].sum(axis=0))
