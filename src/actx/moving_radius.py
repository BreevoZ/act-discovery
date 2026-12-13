"""Z28. Measure moving optical and sky annuli on identical sets of galaxies."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import radius_lists as r,radius_alignment as al,square_offset as so
from .compact import signature
from .pair_reference import cached,check_inputs
from .shell_data import stack

cell,c,m,d,b=r.cell,r.c,r.m,r.d,r.b
BASE=c.BASE/'moving'
FIELDS=cell.FIELDS+[a+f for a in ['inside_','outside_'] for f in cell.FIELDS]+[
       'usable','area5','spectra','matched','other']
BATCH=6


def empty(block,raw):
    h=len(r.MODELS)
    return dict(block=block,parent=np.array(raw),n=np.zeros(h,int),support=np.zeros(h,int),
        rank=np.zeros((h,3),int),gram=np.zeros((h,3,3)),fourth=np.zeros((h,3)),
        peak=np.zeros((h,3)),total=np.zeros((h,3,5,len(FIELDS))),
        response=np.zeros((h,3,3,5,len(FIELDS))),count=np.zeros((h,3)),
        direct=np.zeros(4),fine=np.zeros(4,int),comparison=np.zeros((3,5,5,4)),
        area_error=np.zeros((2,3,5)),pixels=np.zeros(3,int))


def fraction(band):
    return (band[...,1]/band[...,0]).min(axis=(1,2))


def fields(band,spectra,cat):
    values=cell.profiles(band)
    obs=np.concatenate([*values,spectra[...,None],cat],axis=-1)
    if not np.isfinite(obs).all() or obs.shape[1:]!=(3,5,len(FIELDS)):
        raise ArithmeticError('fields')
    return obs


def region(answers,tab,t,x,band,spectra,cat):
    coverage=fraction(band)
    for i,(model,floor) in enumerate(zip(r.MODELS,r.FLOORS)):
        take=coverage>=floor
        answers['support'][i]=take.sum()
        if take.sum()<c.MIN:
            continue
        net,rank=r.residuals(tab.iloc[take],t[take],x[take],model)
        n=len(net)
        y=fields(band[take],spectra[take],cat[take])
        ans=(net.T@y.reshape(n,-1)).reshape(3,3,5,len(FIELDS))
        answers['n'][i]=n
        answers['rank'][i]=rank
        answers['count'][i]=t[take,:,0].sum(axis=0)
        answers['gram'][i]=net.T@net
        answers['fourth'][i]=(net**4).sum(axis=0)
        answers['peak'][i]=np.max(abs(net),axis=0)
        answers['total'][i]=y.sum(axis=0)
        answers['response'][i]=ans
        checks=ans[:,:,:,FIELDS.index('spectra')]@np.array([1.,2.,1.,1.,0.])
        np.testing.assert_allclose(checks if model=='shared' else np.diag(checks),0.,atol=3.e-7)
        for w in al.FILTERS.values():
            v=np.einsum('ijkf,k->ijf',ans,w)
            np.testing.assert_allclose(v[:,:,:5],v[:,:,5:10]+v[:,:,10:15],rtol=2.e-10,atol=2.e-7)


def validate_area(answers,patch,disks,band,k):
    """Subpixel audit on up to 64 positions per area. Direct disk membership at one."""
    truth=patch.brute(k)
    gap=abs(disks[k]-truth)
    np.testing.assert_allclose(disks[k],truth,rtol=5.e-10,atol=2.e-14)
    answers['direct'][:2]=[1,gap.max()]
    answers['pixels'][:]=[patch.flag.size,np.sum(patch.flag>0),np.sum(patch.flag==2)]
    idx=np.linspace(0,len(band)-1,min(64,len(band)),dtype=int)
    ref=cell.rings(patch.measure(4,idx))
    actual=4.*np.pi*np.diff(cell.boundaries(patch.chi)[:,1:].reshape(-1,3,5),
                                  axis=2,prepend=cell.HOLE)
    for j,(values,area) in enumerate([(band,actual),(ref,actual[idx])]):
        answers['area_error'][j]=abs(values[...,0]/area-1.).max(axis=0)
    a=band[idx]
    q,h=fraction(a),fraction(ref)
    good=(q>=.8)&(h>=.8)
    answers['fine'][:]=[len(idx),good.sum(),np.sum((q>=.8)!=(h>=.8)),np.sum((q>=.95)!=(h>=.95))]
    if good.any():
        x=cell.profiles(a[good])[0]
        y=cell.profiles(ref[good])[0]
        dx=x-y
        answers['comparison'][:]=np.stack([dx.sum(axis=0),(dx*dx).sum(axis=0),
             abs(dx).max(axis=0),(x*x).sum(axis=0)],axis=-1)


def measure(inputs,xy,cat,tree,grid,tab,t,x,order,block,raw,audit_pairs):
    ans=empty(block,raw[block])
    idx=order.get(block,[])
    if len(idx)!=raw[block][2]:
        raise ArithmeticError('center count')
    if len(idx)<c.MIN:
        return ans
    sample=tab.iloc[idx]
    v=t[idx]
    spectra=r.optical(sample,v,grid)
    labels=r.catalog(sample,tree,cat.z)
    patch=cell.prepare(inputs,sample.ra.values,sample.dec.values,sample.chi.values,xy)
    circles=patch.measure()
    band=cell.rings(circles)
    k=int(np.argmax(v[:,2,0]))
    validate_area(ans,patch,circles,band,k)
    if audit_pairs:
        target=sample.iloc[[k]]
        np.testing.assert_array_equal(r.direct(target,grid.points)[:,:,0],spectra[k])
        np.testing.assert_array_equal(r.direct(target,cat.xy,cat.z),labels[k])
        ans['direct'][2:]=1
    region(ans,sample,v,x[idx],band,spectra,labels)
    return ans


def version(tag,tab,t,block,cat):
    source=[Path(v.__file__) for v in (r,b,m,d,d.pv,r.cs,al,c.ss,cell,so.ss,so.ilc_cov)]
    return signature(Path(__file__),*source,*[Path(v.__file__).with_suffix('.cpp')
       for v in [b,c.ss,cell]],Path(cell.car_xy.__code__.co_filename),
       Path(so.ilc_cov.belt.__code__.co_filename),so.ss.range_data.MANIFEST,c.key(tag),
       tab.id.values,tab.chi.values,tab.ra.values,tab.dec.values,tab.z.values,
       tab.kind.values,tab.block.values,t,block,cat.xy,cat.z,FIELDS,BATCH)


def verify():
    so.ss.verify_sky()
    check_inputs(['mask4','sources4','inpaint4','triple'])
    print('verified masks and additional y',flush=True)


def collect(tag,verified=False,read_only=False):
    start=monotonic()
    _,_,tab,t,block=d.populations(tag)
    cat=d.cp.Catalogs.read()
    stamp=version(tag,tab,t,block,cat)
    folder=BASE/tag
    names=[folder/f'{i:04d}.npz' for i in range(0,len(block),BATCH)]
    required=any(not p.exists() for p in names)
    prepared=None
    if required:
        if read_only:
            raise ValueError('run moving_radius first')
        if not verified:
            verify()
        cell.native()
        b.native()
    parts=[]
    with so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(names):
            blocks=block[i*BATCH:(i+1)*BATCH]
            def build():
                nonlocal prepared
                if prepared is None:
                    txt,stat,x,grid,raw=r.prepare(tag,inputs[0],tab,t)
                    order=txt.groupby('block').indices
                    xy=cell.cluster_xy(inputs[0],cat.xy)
                    prepared=xy,cat,cKDTree(cat.xy),grid,txt,stat,x,order,raw
                    print(tag,'common optical, belt',len(txt),len(block),flush=True)
                def job(k):
                    *args,raw=prepared
                    return measure(inputs,*args,k,raw,k==blocks[0])
                out=stack(list(pool.map(job,blocks)))
                print(tag,i*BATCH+len(blocks),len(block),round(monotonic()-start,1),flush=True)
                return out
            parts.append(cached(path,signature(stamp,blocks),build))
    val={k:np.concatenate([v[k] for v in parts]) for k in parts[0]}
    np.testing.assert_array_equal(val['block'],block)
    np.testing.assert_array_equal(val['parent'][:,0].sum(),len(tab))
    if not all(np.isfinite(v).all() for v in val.values()):
        raise ArithmeticError('nonfinite summaries')
    if ((np.diff(val['parent'],axis=1)>0).any() or (np.diff(val['n'],axis=1)>0).any()
            or (val['support']>val['parent'][:,2:]).any() or (val['n'].sum(axis=0)<=0).any()):
        raise ArithmeticError('selection accounting')
    for j in [1,2]:
        for field in ['n','total','count']:
            np.testing.assert_array_equal(val[field][:,0],val[field][:,j])
    return val


if __name__=='__main__':
    verify()
    for tag in r.cx.TAGS:
        data=collect(tag,verified=True)
        print(tag,data['n'].sum(axis=0),'checks',data['fine'].sum(axis=0),
             'max area errors',data['area_error'].max(axis=(0,2,3)),flush=True)
