"""Z25c. ACT and eRASS1 neighborhoods for projected label measurements at galaxy positions."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from . import velocity_square_stats as a,cluster_partition as cp
from .compact import signature
from .pair_reference import cached

m=a.m
BASE=m.BASE/'clusters'
R=cp.ARCMIN
CUTS=[.5,1.,2.,4.]
FIELDS=[('y4',1.5),('y4',2.1),('cib4',1.5),('cib4',2.1)]
INDICES=[a.OBS.index(f) for f in FIELDS]
TERMS=['D','X']
CASES=['main','outside5','outside10','outside20','unlinked','strict','strict20',
       'west','xray_clear','both_clear']
ANGLES=['inside5','annulus10','annulus20','outside20','linked','different','inside20']
TAILS=['positive','negative','zero','high_q','high_D']
LIKES=['bright','faint','either']
SETS=ANGLES+TAILS+[t+str(k) for k in CUTS for t in LIKES]
VERSIONS=CASES+['clip'+str(k) for k in CUTS]


def angular(x,y):
    sep=np.linalg.norm(x-y,axis=-1)
    return 2.*np.arcsin(sep*.5)/R


def nearby(pos,z,cat):
    """Any cluster meeting both cuts. Include non-nearest valid redshift candidates."""
    tree=cKDTree(cat.xy)
    distance,idx=tree.query(pos,workers=3)
    dist=2.*np.arcsin(.5*distance)/R
    xd=cKDTree(cat.gas).query(pos,workers=3)[0]
    xray=2.*np.arcsin(.5*xd)/R
    linked=np.zeros(len(pos),bool)
    for first in range(0,len(pos),100000):
        sl=slice(first,first+100000)
        pairs=cKDTree(pos[sl]).sparse_distance_matrix(tree,2.*np.sin(20.*R*.5),output_type='ndarray')
        i,j=pairs['i']+first,pairs['j']
        zz=np.abs(z[i]-cat.z[j])<=.02*(1.+z[i])
        linked[i[zz]]=True
    if np.any(linked&(dist>20.)) or not np.isfinite(dist+xray).all():
        raise ArithmeticError('cluster matching')
    return dist,xray,linked


def verify(pos,z,cat,d,xray,linked):
    """Independent, brute force arctangent separation with neither tree nor chord."""
    out=[]
    for sky,delta in [(cat.xy,d),(cat.gas,xray)]:
        angle=np.arctan2(np.linalg.norm(np.cross(pos[:,None,:],sky[None,:,:]),axis=2),pos@sky.T)/R
        diff=abs(angle.min(axis=1)-delta)
        if diff.max()>2.e-9:
            raise AssertionError('nearest cluster')
        if sky is cat.xy:
            expected=((angle<=20.)&(abs(z[:,None]-cat.z[None,:])<=.02*(1.+z[:,None]))).any(axis=1)
            np.testing.assert_array_equal(expected,linked)
        out.append(diff.max())
    return out


def neighborhoods(tab,q,d,cat):
    x=cp.c.points(tab.ra.values,tab.dec.values)
    z=tab.z.values
    dist,xray,linked=nearby(x,z,cat)
    sample=np.unique(np.r_[np.arange(0,len(tab),max(1,len(tab)//96)),np.flatnonzero(linked)[:32],
                           np.flatnonzero((dist<20.)&~linked)[:32]])
    err=verify(x[sample],z[sample],cat,dist[sample],xray[sample],linked[sample])
    gal=SkyCoord(tab.ra.values,tab.dec.values,unit='deg').galactic
    west=(gal.l.deg>180.)&(abs(gal.b.deg)>20.)
    strict=tab.strict.values.astype(bool)
    far=dist>20.
    masks=np.column_stack([np.ones(len(tab),bool),dist>5.,dist>10.,far,~linked,strict,strict&far,
                           west,west&(xray>20.),west&(xray>20.)&far])
    limits=np.array([np.quantile(abs(q),.99),np.quantile(d,.99)])
    cuts=np.column_stack([dist<=5.,(dist>5.)&(dist<=10.),(dist>10.)&(dist<=20.),far,
                        linked,(dist<=20.)&~linked,~far,q>0.,q<0.,q==0.,
                        abs(q)>=limits[0],d>=limits[1]])
    if np.any((cuts[:,:4].sum(axis=1)!=1)|(cuts[:,3:6].sum(axis=1)!=1)):
        raise ArithmeticError('membership partition')
    return dict(masks=masks,cuts=cuts,n_sample=len(sample),err=err,limits=limits)


def residuals(z,x,y):
    """Return partial residuals of each target and corresponding sky for the two local fits."""
    Z=z/np.maximum(np.linalg.norm(z,axis=0),1.e-12)
    u=np.column_stack([x,y])
    t,_,rank,_=np.linalg.lstsq(Z,u,rcond=1.e-10)
    u-=Z@t
    if abs(Z.T@u).max()>1.e-8*max(1.,np.linalg.norm(u)):
        raise ArithmeticError('projection residual')
    p=u[:,:2]
    v=u[:,2:]
    D=[]
    V=[]
    for j in range(2):
        other=p[:,1-j]
        denom=other@other
        if denom>1.e-10:
            r=p[:,j]-other*((other@p[:,j])/denom)
            a0=v-other[:,None]*((other@v)/denom)
        else:
            r,a0=p[:,j].copy(),v.copy()
        if r@r<=1.e-10:
            r[:]=0.
        D.append(r)
        V.append(a0)
    return np.column_stack(D),np.stack(V,axis=1),rank


def partition(x,sky,y,cuts):
    """Restriction of product, raw product, exposure and number to every Boolean set."""
    signal=x[:,:,None]*sky
    unadjusted=x[:,:,None]*y[:,None,:]
    exposure=x*x
    def aggregate(use):
        # Avoid a tall cube of independent signals and selections.
        product=use.T@signal.reshape(len(x),-1)
        raw=use.T@unadjusted.reshape(len(x),-1)
        return np.stack([product.reshape(-1,2,len(FIELDS)),raw.reshape(-1,2,len(FIELDS)),
                    np.broadcast_to((use.T@exposure)[:,:,None],(use.shape[1],2,len(FIELDS))),
                    np.broadcast_to(use.sum(axis=0)[:,None,None],(use.shape[1],2,len(FIELDS)))],axis=-1)
    out=[aggregate(cuts.astype(float))]
    for lim in CUTS:
        for match in (y>lim,y< -lim,abs(y)>lim):
            weight=match[:,None,:]
            v=np.stack([(weight*signal).sum(axis=0),(weight*unadjusted).sum(axis=0),
                        (weight*exposure[:,:,None]).sum(axis=0),
                        np.broadcast_to(match.sum(axis=0),(2,len(FIELDS)))],axis=-1)
            out.append(v[None,:,:,:])
    allsets=np.concatenate(out)
    expected=aggregate(np.ones((len(cuts),1)))[0]
    for group in [[0,1,2,3],[3,4,5],[6,3],[7,8,9]]:
        np.testing.assert_allclose(allsets[group].sum(axis=0),expected,atol=1.e-8,rtol=1.e-10)
    for j in range(len(ANGLES)+len(TAILS),len(SETS),3):
        np.testing.assert_allclose(allsets[j]+allsets[j+1],allsets[j+2],atol=1.e-8)
    return allsets


def single(tab,q,features,sky,masks,cuts):
    n=np.zeros((len(VERSIONS),2),int)
    d=np.zeros((len(VERSIONS),2))
    num=np.zeros((len(VERSIONS),2,len(FIELDS)))
    for j,case in enumerate(CASES):
        ix=masks[:,j]
        if not ix.any():
            continue
        Z=m.design(tab.iloc[ix],q[ix],None,'main')
        x,u,rank=residuals(Z,features[ix],sky[ix])
        d[j]=(x**2).sum(axis=0)
        num[j]=x.T@sky[ix]
        n[j]=ix.sum(),rank
        np.testing.assert_allclose((x[:,:,None]*u).sum(axis=0),num[j],atol=1.e-7,rtol=1.e-9)
        if case=='main':
            if not ix.all():
                raise ValueError('truncated baseline')
            sets=partition(x,u,sky,cuts)
            for k,limit in enumerate(CUTS,start=len(CASES)):
                n[k]=n[0]
                d[k]=d[0]
                num[k]=x.T@np.clip(sky,-limit,limit)
    return dict(n=n,d=d,num=num,sets=sets)


def collect(tag):
    start=monotonic()
    tab,q,marks,block,_,_=m.o.collect(tag)
    d=marks['diagonal']
    f=m.factors(q,d,marks['self'])[:,1:3]
    cat=cp.Catalogs.read()
    stamp=signature(Path(__file__),Path(m.__file__),Path(cp.__file__),m.o.key(tag),
                    m.v.key(tag),cat.xy,cat.z,cat.gas,block,d,q,f,tab.strict.values,FIELDS)
    hood=cached(BASE/tag/'membership.npz',stamp,lambda:neighborhoods(tab,q,d,cat))
    print(tag,len(tab),'checked positions',hood['n_sample'],'errors',hood['err'],flush=True)
    by=tab.groupby('block').indices
    parts=[]
    t=None
    with ThreadPoolExecutor(max_workers=3) as pool:
        for first in range(0,len(block),12):
            batch=block[first:first+12]
            def build():
                nonlocal t
                if t is None:
                    t=m.plate(tag,tab)[:,INDICES].copy()
                def one(k):
                    i=by[k]
                    return single(tab.iloc[i],q[i],f[i],t[i],hood['masks'][i],hood['cuts'][i])
                rows=list(pool.map(one,batch))
                print(tag,first+len(batch),len(block),round(monotonic()-start,1),flush=True)
                return dict(block=batch,**{k:np.stack([r[k] for r in rows]) for k in rows[0]})
            parts.append(cached(BASE/tag/f'areas_{first:04d}.npz',signature(stamp,batch),build))
    z={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    np.testing.assert_array_equal(z['block'],block)
    np.testing.assert_array_equal(z['n'][:,:len(CASES),0].sum(axis=0),hood['masks'].sum(axis=0))
    z.update({k:hood[k] for k in ('limits','err','n_sample')})
    return z


def validate(z,original):
    np.testing.assert_array_equal(original['block'],z['block'])
    for case in ['main','strict']:
        i=m.CASES.index(case)
        k=CASES.index(case)
        np.testing.assert_array_equal(z['n'][:,k,0],original['n'][:,i])
        np.testing.assert_array_equal(z['n'][:,k,1],original['rank'][:,i])
        for j in range(2):
            d,num=a.area_contrast(original['gram'][:,i,1:3,1:3],original['score'][:,i,1:3],j)
            np.testing.assert_allclose(d,z['d'][:,k,j],rtol=1.e-10,atol=1.e-8)
            np.testing.assert_allclose(num[:,INDICES],z['num'][:,k,j],rtol=1.e-9,atol=1.e-7)
    if not all(np.isfinite(y).all() for y in z.values()) or (z['d']<0.).any():
        raise ValueError('partition support')


def run():
    for tag in m.o.SAMPLES:
        z=collect(tag)
        validate(z,m.collect(tag))


if __name__=='__main__':
    run()
