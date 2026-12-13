"""Z32. Contract template powers with oriented ACT covariance estimates from distant tiles."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
import pandas as pd
from . import pair_displacement as d,ilc_adjoint as old
from .measure import sky_blocks
from .compact import write_csv,signature
from .inference import group_sum

a=d.a
cov=d.cov
geo=a.checks.a
OUT=a.p.c.OUT
B,Y,T,C,S=np.eye(5)
VECTORS={'delta':S-Y,'T':T,'y4':Y,'cib_change':C-Y,'B_minus_T':B-T,
         'triple':S,'cib4':C,'B':B}
CHECKS=['delta','y4','cib_change','B_minus_T']
MODELS={'primary':('primary',20.),'wide':('primary',60.),
        'mask':('mask',20.),'small':('small',20.)}
NAMES=['audit','calibration','variance','transfer','residual']
NB=d.NB
ELL=np.r_[cov.BANDS,(NB+.5)*d.WIDTH]
RANGES={'all':(0,50000),'0_500':(0,500),'500_1000':(500,1000),'1000_2000':(1000,2000),
        '2000_4000':(2000,4000),'4000_up':(4000,50000)}
CUTOFF={'all':np.ones_like(ELL),'sharp':(ELL<4000.).astype(float),
        'taper':.5+.5*np.cos(np.pi*np.clip((ELL-3000.)/1000.,0.,1.))}


@dataclass
class Transfer:
    centers: np.ndarray
    lat: np.ndarray
    dist: np.ndarray
    weights: np.ndarray
    per_mode: np.ndarray
    local: np.ndarray
    pixel: np.ndarray
    source: str
    exclusion: float


@lru_cache(maxsize=48)
def density(n,dec):
    code,wt=d.grid(n,n,dec)
    wt[0]=0.  # removed DC in the weighted plane subtraction
    q=d.bins(code,wt)[:,:NB]/n**2
    if q.min()<=0.:
        raise ArithmeticError('empty angular sector')
    return q


def prepare(cal,blocks,dec,source,exclusion):
    """Powers in per-mode units with the pixel solid angle scaled to the equator."""
    n=int(cal['n'])
    ra=(180.-(cal['x']+(n-1.)/2)/120.)%360.
    lat=cal['dec']
    area=np.cos(np.deg2rad(lat))
    population=np.stack([density(n,t) for t in lat])
    power=cal['power']*(area[:,None,None]/population)[...,None,None]
    center=np.array([old.center(b)[0] for b in blocks])
    dist=abs((center[:,None]-ra+180.)%360.-180.)
    weights=cal['weight']*(dist>=exclusion)
    if weights.sum(axis=1).min()<=0. or not np.isfinite(power).all():
        raise ValueError('calibration')
    weights/=weights.sum(axis=1,keepdims=True)
    pixel=np.cos(np.deg2rad(dec))
    local=(weights@power.reshape(len(power),-1)).reshape(len(blocks),*power.shape[1:])
    local/=pixel[:,None,None,None,None]
    return Transfer(ra,lat,dist,weights,power,local,pixel,source,exclusion)


def project(v,left,right):
    return np.einsum('...ij,i,j->...',v,left,right)


def model(r,case,window):
    # Each area contributes the power of its own template. Off-diagonal
    # area terms are absent. Coherent translations provide an independent check.
    return np.einsum('gsb,gsbij->sbij',window[:,case,:,:NB],r.local)


def gain(v,vec):
    return project(v,vec,T)/project(v,T,T)


def train_influence(r,w,vec,g):
    """Derivative of the pooled slope in the tile and area weights separately.

    w is the two-sector template power in each geographic area, before the
    band overflow is dropped. The survey template itself is held fixed.
    """
    eff=w[:,:,:NB]/r.pixel[:,None,None]
    term=project(r.per_mode,vec-g*T,T)
    den=np.sum(w[:,:,:NB]*project(r.local,T,T))
    product=eff.reshape(len(w),-1)@term.reshape(len(term),-1).T
    pieces=r.weights*product/den
    area=pieces.sum(axis=1)
    tile=pieces.sum(axis=0)-area@r.weights
    np.testing.assert_allclose([area.sum(),tile.sum()],0.,atol=1.e-10)
    return area,tile


def grouped(v):
    if len(v)<2:
        raise ValueError('regions')
    return np.sqrt(len(v)/(len(v)-1.)*np.sum(v*v,axis=0))


def summary(x,vec):
    yy=project(x,vec,vec)
    tt=project(x,T,T)
    yt=project(x,vec,T)
    if min(yy,tt)<=0. or yt*yt>yy*tt*(1.+1.e-10):
        raise ArithmeticError('covariance')
    return dict(sd=np.sqrt(yy),sd_T=np.sqrt(tt),corr=yt/np.sqrt(yy*tt),gain=yt/tt,
                sd_res=np.sqrt(max(0.,yy-yt*yt/tt)))


def audit(ref,z):
    mid=len(d.SHIFT)//2
    for j,key in enumerate(ref.cases):
        act=ref.use[:,j]
        for k,f in enumerate(a.FIELDS):
            measured=z['direct'][:,j,k]
            target=ref.target[:,j,k]
            zero=z['shifted'][:,:,j,k,mid]
            spectral=z['terms'][:,:,j,k].sum(axis=(-1,-2))
            yield dict(case=key,field=f,groups=act.sum(),target=ref.value[j,k],
                total=measured.sum(),max_error=abs(measured-target).max(),
                shift_error=abs(zero-target[:,None]).max(),
                spectrum_error=abs(spectral-target[:,None]).max(),
                max_dc=abs(z['dc'][:,j]).max(),power=z['area'][:,j].sum(),
                above=z['window'][:,j,:,-1].sum()/z['area'][:,j].sum())


def calibration(name,r,cal):
    pos=r.weights>0.
    return dict(model=name,charts=len(cal['x']),n=int(cal['n']),min_RA=r.exclusion,
          min_used=pos.sum(axis=1).min(),max_used=pos.sum(axis=1).max(),
          closest=r.dist[pos].min(),nt_eff=1./np.square(r.weights).sum(axis=1).max(),
          max_weight=r.weights.max(),min_cos=r.pixel.min(),digest=signature(cov.filename(r.source)))


def compare(ref,z):
    for row in audit(ref,z):
        yield 'audit',row
    for name,(src,exclusion) in MODELS.items():
        cal=cov.read(src)
        r=prepare(cal,ref.blocks,z['dec'],src,exclusion)
        yield 'calibration',calibration(name,r,cal)
        for j,key in enumerate(ref.cases):
            ok=ref.use[:,j]
            actual=ref.delta[ok,j]
            cov0=(actual.T@actual)*len(actual)/(len(actual)-1)
            meta=dict(model=name,case=key)
            v=model(r,j,z['window'])
            for band,(lo,hi) in RANGES.items():
                sel=(ELL[:NB]>=lo)&(ELL[:NB]<hi)
                block=v[:,sel].sum(axis=(0,1))
                for what,vec in VECTORS.items():
                    yield 'variance',dict(**meta,band=band,field=what,**summary(block,vec))
            total=v.sum(axis=(0,1))
            for field in CHECKS:
                vec=VECTORS[field]
                f=dict(**meta,field=field)
                g=gain(total,vec)
                area,tile=train_influence(r,z['window'][:,j],vec,g)
                b=sky_blocks(r.centers,r.lat)
                est=ref.value[j]
                raw=est@vec
                uncorrected=actual@vec
                score=actual@(vec-g*T)
                temp=est@T
                mu=raw-g*temp
                yield 'transfer',dict(**f,**summary(total,vec),value=raw,t=temp,residual=mu,
                    train_se=grouped(group_sum(tile,b)),template_se=grouped(area[ok]),
                    **{'observed_'+k:x for k,x in summary(cov0,vec).items()})
                for width,off in geo.GEO:
                    labels=geo.merge_blocks(ref.blocks[ok],width,off)
                    power=sky_blocks(r.centers,r.lat,width,off)
                    groups=group_sum(np.column_stack([uncorrected,actual@T,score,area[ok]]),labels)
                    err=grouped(groups)
                    full_score=group_sum(np.r_[score-temp*area[ok],-temp*tile],np.r_[labels,power])
                    joint=grouped(full_score)
                    yield 'residual',dict(**f,width=width,offset=off,groups=len(groups),
                        gain=g,train_se=grouped(group_sum(tile,power)),template_se=err[3],
                        raw=raw,raw_se=err[0],t=temp,t_se=err[1],removed=g*temp,value=mu,
                        se=err[2],stat=mu/err[2],joint_se=joint,joint_stat=mu/joint,
                        corr=np.corrcoef(groups[:,:2].T)[0,1])


def save(name,files,iterator):
    output={k:[] for k in files}
    for file,row in iterator:
        output[file].append(row)
    result={}
    for path,rows in output.items():
        table=pd.DataFrame(rows)
        numeric=table.select_dtypes(include='number').values
        if not len(rows) or not np.isfinite(numeric).all():
            raise ArithmeticError(path)
        result[path]=table
    for file,table in result.items():
        write_csv(OUT/f'{name}_{file}.csv',table)
    return result


if __name__=='__main__':
    ref,z=d.collect()
    t=save('pair_spectrum',NAMES,compare(ref,z))
    print(t['calibration'].to_string(index=False))
    print(t['transfer'].query("field=='delta' or model=='primary'").to_string(index=False))
