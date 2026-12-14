"""Z58. Observed LRG environments before vetoing ACT source pixels."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from scipy.spatial import cKDTree
from . import velocity_data as vd,periodic_caps as pc,pair_reference as pr,geometry as geo
from . import robustness as rb,conditional_data as cd,cap_mask
from .compact import signature,write_csv
from .fetch import ROOT,raw

C=299792.458
OPTICAL=['lrg_ngc','lrg_sgc']
BASE=vd.FOLDER/'compact'/'companion_mask'
N=2138627


def write(key,rows):
    write_csv(ROOT/'results'/('companion_mask_'+key+'.csv'),pd.DataFrame(rows))


def source():
    pr.check_inputs(OPTICAL)
    t=vd.catalog('lrg')
    if len(t)!=N or not np.all(t.z.between(.4,1.1)) or t.weight.min()<=0.:
        raise ValueError('catalog selection')
    ids=[]
    for j,name in enumerate(OPTICAL):
        with fits.open(raw(name),memmap=True) as hdul:
            ids.append(hdul[1].data['TARGETID'].astype(np.int64))
    if sum(map(len,ids))!=N or len(np.unique(np.concatenate(ids)))!=N:
        raise ValueError('duplicate or missing LRG')
    return t


def footprint(t):
    pre=np.flatnonzero((t.z.values>=.45)&(t.z.values<1.05)&(t.dec.values>=-34.5)&(t.dec.values<23.))
    b=SkyCoord(t.ra.values[pre],t.dec.values[pre],unit='deg').galactic.b.deg
    sky=pre[abs(b)>20.]
    hdr,prefix=vd.grid('mask4')
    order=np.argsort(t.dec.values[sky],kind='stable')
    x=sky[order]
    accept=pc.caps(prefix,hdr,t.ra.values[x],t.dec.values[x],16.)
    return np.sort(x[accept]),np.array([len(t),len(pre),len(sky),accept.sum()],dtype=int)


def minimum(owner,index,score,n):
    """Select by score, resolving any exact tie by full row number."""
    value=np.full(n,np.inf)
    np.minimum.at(value,owner,score)
    use=score==value[owner]
    match=np.full(n,np.iinfo(np.int32).max,dtype=np.int32)
    np.minimum.at(match,owner[use],index[use])
    match[~np.isfinite(value)]=-1
    return value,match


def small(x):
    if x.min()<0 or x.max()>65535:
        raise ArithmeticError('counter overflow')
    return x.astype(np.uint16)


def neighbors(t,idx,tree,unit):
    """One anchor appears once. Full pair arrays live only in this batch."""
    ra,dec,z=[t[k].values for k in ('ra','dec','z')]
    limit=2*np.sin(7.*geo.ARCMIN/2.)+1.e-12
    candidates=tree.query_ball_point(unit[idx],limit,workers=3,return_sorted=True)
    n=len(idx)
    i=np.repeat(np.arange(n),[len(q) for q in candidates])
    j=np.concatenate(candidates).astype(int)
    keep=j!=idx[i]
    i,j=i[keep],j[keep]
    d=abs(geo.vector(ra[idx[i]],dec[idx[i]],ra[j],dec[j]))
    # Inner counts are checks on angular crowding only.
    inner=d<4.
    rings=np.bincount(i[inner]*4+np.floor(d[inner]).astype(int),minlength=n*4).reshape(n,4)
    take=(d>=4.)&(d<7.)
    i,j,r=i[take],j[take],d[take]
    dv=C*abs(np.log1p(z[idx[i]])-np.log1p(z[j]))
    nt=np.bincount(i*6+np.floor(2*(r-4.)).astype(int),minlength=n*6).reshape(n,6)
    near=np.bincount(i[dv<=1500.],minlength=n)
    ang,nbr=minimum(i,j,r,n)
    vel,closest=minimum(i,j,dv,n)
    return dict(hist=small(nt),inner=small(rings),nclose=small(near),angle=ang,
                speed=vel,angular_id=nbr,companion=closest)


def summarize(t,idx):
    unit=rb.xyz(t.ra.values,t.dec.values)
    tree=cKDTree(unit)
    out={}
    for k in range(0,len(idx),8192):
        chunk=neighbors(t,idx[k:k+8192],tree,unit)
        for name,v in chunk.items():
            out.setdefault(name,[]).append(v)
        if k%(32*8192)==0:
            print('optical',k+len(chunk['angle']),'/',len(idx),flush=True)
    return {name:np.concatenate(rows) for name,rows in out.items()}


def build(t):
    pr.check_inputs(['mask4'])
    idx,flow=footprint(t)
    print('footprint',flow,flush=True)
    data=summarize(t,idx)
    return dict(index=idx.astype(np.int32),flow=flow,**data)


def validate(t,d):
    use=d['hist'].sum(axis=1)>0
    a=d['index'][use]
    if (np.diff(d['index'])<=0).any() or len(d['index'])!=d['flow'][-1]:
        raise ValueError('anchor order')
    for key in ['angle','speed']:
        np.testing.assert_equal(np.isfinite(d[key]),use)
    for key in ['companion','angular_id']:
        np.testing.assert_equal(d[key]>=0,use)
        if np.any(d[key][use]==a):
            raise ArithmeticError('self match')
    k=d['angular_id'][use]
    v=d['companion'][use]
    ra,dec,z=t.ra.values,t.dec.values,t.z.values
    r=abs(geo.vector(ra[a],dec[a],ra[k],dec[k]))
    sep=abs(geo.vector(ra[a],dec[a],ra[v],dec[v]))
    np.testing.assert_allclose(r,d['angle'][use],rtol=0.,atol=1.e-10)
    np.testing.assert_allclose(d['speed'][use],C*abs(np.log((1+z[a])/(1+z[v]))),rtol=0.,atol=2.e-9)
    np.testing.assert_equal(d['nclose']>0,d['speed']<=1500.)
    if np.any((r<4.)|(sep+1.e-10<r)|(sep>=7.)):
        raise ArithmeticError('outside annulus')


def collect(read_only=True):
    t=source()
    path=BASE/'optical.npz'
    key=signature(*[Path(v) for v in [__file__,vd.__file__,pc.__file__,cd.__file__,geo.__file__,
                  rb.__file__,cap_mask.__file__]],pr.DATA/'checksums.json',pr.DATA/'sources.json',
                  t[['id','kind']].values,t[['ra','dec','z','weight']].values)
    if read_only and not path.exists():
        raise ValueError('run companion_mask_data first')
    d=pr.cached(path,key,lambda:build(t))
    validate(t,d)
    if not read_only:
        print('optical summary bytes',path.stat().st_size,flush=True)
    return t,d


def selected(t,d):
    ok=d['hist'].sum(axis=1)>0
    tab=t.iloc[d['index'][ok]].reset_index(drop=True)
    survey={k:v[ok] for k,v in d.items() if k!='flow'}
    idx=survey['companion']
    survey['count']=survey['hist'].sum(axis=1,dtype=int)
    survey['companion_z']=t.z.values[idx]
    survey['companion_deep']=t.deep.values[idx]
    survey['companion_weight']=t.weight.values[idx]
    survey['companion_sep']=abs(geo.vector(tab.ra.values,tab.dec.values,t.ra.values[idx],t.dec.values[idx]))
    return tab,survey


def run():
    t,d=collect(False)
    flow=[dict(step=name,anchors=val) for name,val in zip(
            ['full','redshift_dec','galactic','footprint'],d['flow'],strict=True)]
    q,s=selected(t,d)
    flow.append(dict(step='nonempty',anchors=len(q)))
    out=[]
    for case,k in [('near',s['speed']<=1500.),('intermediate',(s['speed']>1500.)&(s['speed']<5000.)),
                   ('projected',s['speed']>=5000.)]:
        ref=s['companion'][k]
        _,multiplicity=np.unique(ref,return_counts=True)
        flow.append(dict(step=case,anchors=k.sum()))
        out.append(dict(group=case,anchors=k.sum(),distinct=len(multiplicity),most=multiplicity.max(),
            reciprocal_candidates=np.isin(ref,s['index'][k]).sum(),also_angular=(ref==s['angular_id'][k]).sum(),
            deep=q.deep.values[k].mean(),mean_z=q.z.values[k].mean(),mean_count=s['count'][k].mean(),
            mean_angle=s['angle'][k].mean(),mean_separation=s['companion_sep'][k].mean(),
            mean_weight=q.weight.values[k].mean(),multi=(s['nclose'][k]>1).sum()))
    print(flow,flush=True)
    write('flow',flow)
    write('optical',out)


if __name__=='__main__':
    run()
