"""Z31. Regional raw products for a linear two-density by ACT profile estimator."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import pair_field_catalog as survey,moving_mask as k
from .shell_data import stack
from .pair_reference import cached
from .compact import signature

s,c,d,r,cell,al,grid=k.s,k.c,k.d,k.r,k.cell,k.al,survey.grid
FIELDS=k.FIELDS
FILTERS=list(al.FILTERS)
VARIANTS=['main','strict','select5','mask5','low','deep']
BASE=survey.BASE/'matrix'
CHUNK=12000
BATCH=4
OBS=(2,len(FIELDS),3)


def blank(block):
    n=len(VARIANTS)
    # Anchor list, neighbor list, radial shell, kernel and optical radius.
    full=(3,3,5,2,3)
    short=(n,3,3,2,3)
    return dict(block=block,initial=np.zeros(3,int),n=np.zeros((n,3),int),
        norm=np.zeros((n,3)),norm2=np.zeros((n,3)),redshift=np.zeros((n,3)),
        empty=np.zeros((n,3,3),int),obs=np.zeros((n,3)+OBS),
        optical=np.zeros(short),cross=np.zeros(short+OBS),
        full_optical=np.zeros(full),full_cross=np.zeros(full+OBS),audit=np.zeros(5))


def compress(a):
    """Rows x neighbors x shells x kernels x radii. Keep compensated near and far."""
    return np.stack([a[:,:,0,0]+a[:,:,1,0],a[:,:,4,0]],axis=2)


def products(q,optical,obs):
    v=optical.reshape(len(q),-1)
    w=obs.reshape(len(q),-1)
    total=q@v
    cross=v.T@(q[:,None]*w)
    return total.reshape(optical.shape[1:]),cross.reshape(optical.shape[1:]+obs.shape[1:])


def record(ans,tab,optical,obs,remasked,strict,outside):
    ids=tab.list_id.values
    q=tab.q.values
    z=tab.z.values
    count=optical[:,0,:2,1].sum(axis=1)
    empty=count==0.
    short=compress(optical)
    take=[np.ones(len(tab),bool),strict,outside,outside,z<.75,tab.kind.values%10>=3]
    for i in range(3):
        pos=ids==i
        if not pos.any():
            continue
        xx,xy=products(q[pos],optical[pos],obs[pos])
        ans['full_optical'][i]+=xx
        ans['full_cross'][i]+=xy
        for j,sel in enumerate(take):
            use=pos&sel
            n=use.sum()
            if not n:
                continue
            weight=q[use]
            y=(remasked if VARIANTS[j]=='mask5' else obs)[use]
            ans['n'][j,i]+=n
            ans['norm'][j,i]+=weight.sum()
            ans['norm2'][j,i]+=weight@weight
            ans['redshift'][j,i]+=weight@z[use]
            ans['empty'][j,i]+=empty[use].sum(axis=0)
            ans['obs'][j,i]+=(weight@y.reshape(n,-1)).reshape(OBS)
            ox,oy=products(weight,short[use],y)
            ans['optical'][j,i]+=ox
            ans['cross'][j,i]+=oy


def fields(band,labels):
    if (band[...,1]<=0.).any():
        raise ValueError('empty band')
    y=np.concatenate([band[...,3:8]/band[...,1:2],band[...,1:2]/band[...,0:1],labels],axis=-1)
    return k.filters(y)


def audit_catalog(row,cat,expected):
    # The shared position validator expects a positive weight with the Z28 name.
    target=row.rename(columns={'q':'weight'})
    np.testing.assert_array_equal(r.direct(target,cat.xy,cat.z),expected)


def batch(ans,patch,tab,index,ref,cat,tree,audit):
    circles=patch.measure(indices=index)
    band=cell.rings(circles)
    frac=s.fraction(band)
    keep=frac>=.8
    if not keep.any():
        return False
    v=tab.iloc[index[keep]]
    optical=ref.measure(v.ra.values,v.dec.values,v.chi.values)
    labels=r.catalog(v,tree,cat.z)
    if audit:
        j=int(np.argmax(optical[:,0,:2,1,2].sum(axis=1)))
        local=np.flatnonzero(keep)[j]
        brute=patch.brute(index[local])
        np.testing.assert_allclose(circles[local],brute,rtol=5.e-10,atol=2.e-14)
        row=v.iloc[[j]]
        audit_catalog(row,cat,labels[j])
        x=row.iloc[0]
        truth=ref.brute(x.ra,x.dec,x.chi)
        np.testing.assert_allclose(optical[j],truth,rtol=2.e-10,atol=2.e-9)
        ans['audit'][:]=[1,abs(circles[local]-brute).max(),abs(truth-optical[j]).max(),
                          float(x.list_id),1]
    original=band[keep]
    clear=k.outside(original)
    outside=s.fraction(clear)>=.8
    obs=fields(original,labels)
    remasked=np.zeros_like(obs)
    if outside.any():
        remasked[outside]=fields(clear[outside],labels[outside])
    record(ans,v,optical,obs,remasked,frac[keep]>=.95,outside)
    return True


def region(inputs,xy,cat,tree,ref,anchors,group,block,audit):
    ans=blank(block)
    tab=anchors.iloc[group[block]]
    ans['initial']=np.bincount(tab.list_id.values,minlength=3)
    patch=cell.prepare(inputs,tab.ra.values,tab.dec.values,tab.chi.values,xy)
    # Mix lists across chunks so the direct checks cover multiple center types.
    rng=np.random.default_rng([87413,int(block)])
    order=rng.permutation(len(tab))
    for start in range(0,len(order),CHUNK):
        ok=batch(ans,patch,tab,order[start:start+CHUNK],ref,cat,tree,audit)
        if ok:
            audit=False
    return ans


def validate(z,blocks):
    np.testing.assert_array_equal(z['block'],blocks)
    if not all(np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('nonfinite aggregate')
    n=z['n']
    if ((n[:,0]>z['initial']).any() or (n>n[:,:1]).any() or
       (z['empty']>n[...,None]).any() or (np.diff(z['empty'],axis=-1)>0).any() or
       (z['norm']<0.).any() or not np.array_equal(z['norm']>0.,n>0)):
        raise ArithmeticError('anchor selection')
    if (z['norm']**2>z['norm2']*n+1.e-5).any():
        raise ArithmeticError('weight bound')
    for key in ['n','norm','norm2','redshift','empty','optical']:
        np.testing.assert_array_equal(z[key][:,2],z[key][:,3])
    for key in ['obs','cross']:
        np.testing.assert_allclose(z[key][:,2,...,-2:,:],z[key][:,3,...,-2:,:],atol=2.e-8)
    for key in ['optical','cross']:
        full=z['full_'+key]
        near=full[:,:,:,0,0]+full[:,:,:,1,0]
        far=full[:,:,:,4,0]
        np.testing.assert_allclose(z[key][:,0],np.stack([near,far],axis=3),
                                   rtol=1.e-9,atol=1.e-7)
    if (z['full_optical'][:,:,:,:,1,:]<0.).any():
        raise ArithmeticError('negative uncentered count')


def version(cat,blocks):
    return signature(Path(__file__),survey.signature_base(),c.OUT/'pair_field_catalog.csv',
        Path(s.__file__),Path(k.__file__),Path(d.__file__),Path(d.cp.__file__),
        *[Path(module.__file__) for module in [r,al,cell,s.so.ss,s.so.ilc_cov]],
        Path(cell.__file__).with_suffix('.cpp'),Path(cell.car_xy.__code__.co_filename),
        Path(s.so.ilc_cov.belt.__code__.co_filename),s.so.ss.range_data.MANIFEST,
        cat.xy,cat.z,blocks,CHUNK,BATCH,FIELDS,FILTERS,VARIANTS,c.MIN)


def collect(read_only=False):
    start=monotonic()
    blocks=np.unique(c.vd.sample('lrg').block)
    cat=d.cp.Catalogs.read()
    stamp=version(cat,blocks)
    paths=[BASE/f'{q:04d}.npz' for q in range(0,len(blocks),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run pair_field first')
        s.verify()
        cell.native()
        grid.native()
    data=None
    parts=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=4) as pool:
        for i,path in enumerate(paths):
            group=blocks[i*BATCH:(i+1)*BATCH]
            def build():
                nonlocal data
                if data is None:
                    a,b,ref,info=survey.prepare(inputs[0])
                    np.testing.assert_array_equal(b,blocks)
                    survey.check(info)
                    data=cell.cluster_xy(inputs[0],cat.xy),cat,cKDTree(cat.xy),ref,a,a.groupby('block').indices
                def job(block):
                    return region(inputs,*data,block,block==group[0])
                answer=stack(list(pool.map(job,group)))
                validate(answer,group)
                print('pair field',i*BATCH+len(group),len(blocks),round(monotonic()-start,1),
                         answer['n'][:,0].sum(axis=0),flush=True)
                return answer
            parts.append(cached(path,signature(stamp,group),build))
    z={key:np.concatenate([m[key] for m in parts]) for key in parts[0]}
    validate(z,blocks)
    return z


if __name__=='__main__':
    z=collect()
    print(z['n'].sum(axis=0),z['audit'][:,:3].max(axis=0))
