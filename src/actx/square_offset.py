"""Z25d. Construct paired, cluster-cleared displacements without new pixel archives."""
from contextlib import nullcontext
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import square_cluster as c,even_offsets as eo,shell_displaced as ss
from . import ilc_cov,shift_stream,shift_plate as sp,sky_shifts as sky
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

a=c.a
m=c.m
BASE=m.BASE/'offsets'
PARENTS=['main','outside20','strict','strict20']
MODES=['parent','near','far']
OBS=[(field,radius) for radius in sp.R for field in eo.FIELDS]
LABELS=['center','symmetric','odd','quadratic']
IDX=[a.OBS.index(col) for col in OBS]


def coverage(tree,ra,dec,valid):
    """Mask each shifted sightline using the same angular threshold as the center."""
    i,j=np.nonzero(valid)
    xyz=c.cp.c.points((ra[i]+sky.RA[j]/60.)%360.,dec[i])
    upper=2.*np.sin(20.*c.R*.5)
    d=tree.query(xyz,distance_upper_bound=upper+1.e-12,workers=1)[0]
    keep=np.zeros_like(valid)
    keep[i,j]=d>upper
    return keep


def supports(valid,strict,clear):
    if (np.any((clear|strict)&~valid) or not valid[:,0].all()
        or valid.shape[1]!=33 or valid.dtype!=np.bool_):
        raise ValueError('mask alignment')
    for j,flag in enumerate([valid,clear,strict,strict&clear]):
        yield j,0,flag[:,0],None
        for k,mode in enumerate(MODES[1:],start=1):
            take,both=eo.select(flag,mode)
            yield j,k,take,both[take]


def region(tab,q,features,cube,center,valid,strict,tree):
    if not np.array_equal(np.isfinite(cube),np.broadcast_to(valid[:,:,None,None],cube.shape)):
        raise ValueError('incomplete cube')
    np.testing.assert_array_equal(strict[:,0],tab.strict.to_numpy())
    np.testing.assert_allclose(cube[:,0],center,atol=5.e-9,rtol=7.e-8)
    clear=coverage(tree,tab.ra.values,tab.dec.values,valid)
    n=np.zeros((len(PARENTS),len(MODES),3),int)
    d=np.zeros(n.shape[:2]+(2,))
    num=np.zeros(d.shape+(len(LABELS),len(OBS)))
    for j,k,take,both in supports(valid,strict,clear):
        if not take.any():
            continue
        z=m.design(tab.iloc[take],q[take],None,'main')
        x,_,rank=c.residuals(z,features[take],np.empty((take.sum(),0)))
        d[j,k]=(x*x).sum(axis=0)
        n[j,k]=take.sum(),rank,0 if both is None else both.sum()
        num[j,k,:,0]=x.T@center[take].reshape(len(x),-1)
        if k:
            y,_=eo.predict(cube[take],both,MODES[k])
            v=y[:,1:].reshape(len(x),-1)
            num[j,k,:,1:y.shape[1]]=(x.T@v).reshape(2,-1,len(OBS))
    return dict(n=n,d=d,num=num,block=tab.block.iloc[0],valid=valid.sum(),clear=clear.sum(),
                mx=abs(cube[:,0]-center).max(axis=(0,1)))


def input_key(tag,cat):
    for field,expected in [(sky.RA[1:],eo.RA),(sp.FIELDS,['B','Y','T','C']),
                           (sp.R,[1.5,2.1]),(eo.FIELDS,['B','y4','T','cib4'])]:
        np.testing.assert_array_equal(field,expected)
    deps=[Path(lib.__file__) for lib in (c,eo,m,ss,ilc_cov,shift_stream,sp,sky)]
    return signature(Path(__file__),*deps,cat.xy,m.o.key(tag),m.v.key(tag),sky.filename(tag),
               sp.path(tag) if tag=='lrg' else 'stream',PARENTS,MODES,OBS,LABELS,sky.RA)


def validate(z,parent):
    np.testing.assert_array_equal(z['block'],parent['block'])
    for j,name in enumerate(PARENTS):
        k=c.VERSIONS.index(name)
        np.testing.assert_array_equal(z['n'][:,j,0,:2],parent['n'][:,k])
        np.testing.assert_allclose(z['d'][:,j,0],parent['d'][:,k],rtol=1.e-10,atol=1.e-9)
        selected=z['num'][:,j,0,:,0][:,:,[OBS.index(f) for f in c.FIELDS]]
        np.testing.assert_allclose(selected,parent['num'][:,k],rtol=1.e-9,atol=1.e-8)
    if (np.any(z['n'][:,:,1:,0]>z['n'][:,:,:1,0]) or np.any(z['clear']>z['valid'])
        or np.any(z['n'][:,[1,3]][:,:,:,[0,2]]>z['n'][:,[0,2]][:,:,:,[0,2]])
        or np.any(z['n'][:,2:][:,:,:,[0,2]]>z['n'][:,:2][:,:,:,[0,2]])
        or not all(np.isfinite(v).all() for v in z.values())):
        raise ArithmeticError('eligibility')


def collect(tag,cat,verified=False):
    start=monotonic()
    parent=c.collect(tag)
    blocks=parent['block']
    stamp=input_key(tag,cat)
    paths=[BASE/tag/f'{i}.npz' for i in blocks]
    pending=any(not path.exists() for path in paths)
    stream=pending and tag!='lrg'
    if pending:
        tab,q,data,block,_,_=m.o.collect(tag)
        np.testing.assert_array_equal(block,blocks)
        features=m.factors(q,data['diagonal'],data['self'])[:,1:3]
        foot,mask=sky.load(tag,tab)
        valid=(foot>0)&(mask>0)
        strict=valid&(mask==2)
        center=m.plate(tag,tab)[:,IDX].reshape(len(q),2,4)
        by=tab.groupby('block').indices
        tree=cKDTree(cat.xy)
        if stream and not verified:
            ss.verify_sky()
            verified=True
        if not stream:
            plate=sp.apertures('lrg',tab)
    rows=[]
    with (ilc_cov.strips() if stream else nullcontext()) as maps:
        def one(i):
            b=blocks[i]
            def build():
                ix=by[b]
                table=tab.iloc[ix]
                cube=shift_stream.block_plate(*maps[:3],table,valid[ix],4) if stream else plate[ix]
                return region(table,q[ix],features[ix],cube,center[ix],valid[ix],strict[ix],tree)
            return cached(paths[i],signature(stamp,int(b)),build)
        with ThreadPoolExecutor(max_workers=1 if stream else 3) as pool:
            for i,r in enumerate(pool.map(one,range(len(blocks)))):
                rows.append(r)
                if pending and (i+1)%18==0:
                    print(tag,i+1,len(blocks),round(monotonic()-start,1),flush=True)
    z=stack(rows)
    validate(z,parent)
    print(tag,len(blocks),'sites',z['valid'].sum(),'clear',z['clear'].sum(),
          'error',z['mx'].max(axis=0),round(monotonic()-start,1),flush=True)
    return z,verified


def run():
    cat=c.cp.Catalogs.read()
    verified=False
    for tag in m.o.SAMPLES:
        _,verified=collect(tag,cat,verified)


if __name__=='__main__':
    run()
