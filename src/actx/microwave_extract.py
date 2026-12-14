"""Z50. Native microwave image moments on and away from single source masks."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from . import astrometry_centers as c
from .compact import signature
from .geometry import ARCMIN

x=c.x
pr=x.pr
MAPS=['y4','tsznull','cib4','triple']
SCALES=[1.e6,1.,1.e6,1.e6]
BASE=x.BASE.parent/'microwave'
# +60 native pixels is 30 coordinate arcmin. All controls preserve the residues.
OFFSETS=[(0,0),(60,0),(-60,0),(0,60),(0,-60)]
LABELS=['on','west','east','north','south']
NY,NX=10320,43200
STEP=ARCMIN/2.
BINS=16
VALUES=['core','edge','west','north']
FLAGS=['core_ok','edge_ok','clean_core','clean_outer','loose','clean_halo']


def selection():
    t,_=c.components()
    k=t['mask'].eq('S')&t.group.eq('single')&t.lat.abs().gt(20.)
    t=t.loc[k].reset_index(drop=True)
    if (t[['x','y']].values%1.).any() or t.component.duplicated().any():
        raise ValueError('distinct integer sites')
    return t


def grid(h,name):
    if not (h['CTYPE1']=='RA---CAR' and h['CTYPE2']=='DEC--CAR' and
            h['CRVAL1']==h['CRVAL2']==0. and h['NAXIS1']==NX and h['NAXIS2']==NY and
            abs(120*h['CDELT2']-1.)<1.e-12 and abs(120*h['CDELT1']+1.)<1.e-12 and
            h['CRPIX1']==21601. and h['CRPIX2']==7560.5 and
            h['BITPIX']==-32 and h['BUNIT']==('uK' if name=='tsznull' else 'Compton-y') and
            h.get('BSCALE',1.)==1. and h.get('BZERO',0.)==0.):
        raise ValueError('unexpected released map '+name)


def images(stack):
    _,masks=x.load(stack)
    maps=[]
    for name in MAPS:
        h=stack.enter_context(fits.open(x.raw(name),memmap=True))[0]
        grid(h.header,name)
        maps.append(h.data)
    return masks,maps


def layout(y):
    """Flatten all pixel offsets in an 8 arcmin cap, grouped by central row."""
    y=np.asarray(y)
    if np.any((y<0)|(y>=NY)):
        raise ValueError('central row')
    d=(y+.5-7560)*STEP
    # Half-integer column offsets. Bound follows from the spherical chord.
    mind=np.cos(abs(d).max()+16*STEP)
    width=int(np.ceil(2*np.arcsin(np.sin(8*STEP)/mind)/STEP+.5))
    h,w=np.mgrid[-16:17,-width:width+1]
    v=h.ravel()
    u=w.ravel()
    lat=d[:,None]+STEP*v
    da=(u-.5)*STEP
    co=np.cos(lat)
    sl=np.sin(lat)
    sd=np.sin(d)[:,None]
    cd=np.cos(d)[:,None]
    dx=co*np.sin(da)
    dy=cd*sl-sd*co*np.cos(da)
    z=sd*sl+cd*co*np.cos(da)
    sine=np.hypot(dx,dy)
    r=np.arctan2(sine,z)/STEP
    rows,where=np.nonzero(r<=BINS)
    i=rows,where
    rings=np.ceil(r[i]).astype(int)-1
    if (rings<0).any():
        raise ArithmeticError('missing tangent direction')
    return dict(slot=rows,du=u[where],dv=v[where],ring=rings,area=co[i],
                west=dx[i]/sine[i],north=dy[i]/sine[i])


def addresses(col,row):
    """Use one geometric calculation per central row, including repeated rows."""
    unique,inv=np.unique(row,return_inverse=True)
    shape=layout(unique)
    n=np.bincount(shape['slot'])
    sizes=n[inv]
    index=np.repeat(np.arange(len(col)),sizes)
    start=np.cumsum(n)-n
    ptr=np.arange(len(index))+(start[inv]-np.cumsum(sizes)+sizes)[index]
    coord={key:v[ptr] for key,v in shape.items() if key!='slot'}
    x0=(col[index]+coord.pop('du'))%NX
    y0=row[index]+coord.pop('dv')
    return index,x0,y0,coord


def masks_at(masks,u,v):
    """Both mask rows whose centers bracket each native science pixel."""
    f,s,i=masks
    a=v.clip(0,NY-2)
    inside=(v==a)&(f[a,u]>.99)&(f[a+1,u]>.99)
    safe=inside&(i[a,u]==128)&(i[a+1,u]==128)
    clean=safe&(s[a,u]==128)&(s[a+1,u]==128)
    return safe,clean


def flags(n,j,rings,safe,clean):
    def full(ok):
        return np.bincount(j[~ok],minlength=n)==0
    core=rings<6
    outer=rings>=8
    inner=full(~core|safe)
    edge=full(~outer|clean)
    clear=full(~core|clean)
    return np.column_stack([inner,inner&edge,clear,edge,inner&full(~outer|safe),
                            inner&full((rings<7)|clean)])


def weights(n,j,d):
    b=d['ring']
    area=d['area']
    cell=j*BINS+b
    norm=np.bincount(cell,weights=area,minlength=n*BINS).reshape(n,BINS)
    if (norm<=0.).any():
        raise ArithmeticError('empty radial bin')
    use=b<3
    h=j[use]
    w=area[use]/norm[:,:3].sum(axis=1)[h]
    tangent=[]
    for key in ('west','north'):
        comp=d[key][use]
        mean=np.bincount(h,weights=w*comp,minlength=n)
        tangent.append(2.*w*(comp-mean[h]))
    return norm,cell,h,tangent


def quantify(z,norm,cell,h,tangent,area,inside):
    """All factors of cos(dec) apply to exact CAR pixel area up to a common constant."""
    n=len(norm)
    sums=np.bincount(cell,weights=area*z,minlength=n*BINS).reshape(n,BINS)
    def avg(lo,hi):
        return sums[:,lo:hi].sum(axis=1)/norm[:,lo:hi].sum(axis=1)
    west,north=[np.bincount(h,weights=k*z[inside],minlength=n) for k in tangent]
    return np.column_stack([avg(0,2)-avg(4,6),avg(8,10)-avg(14,16),west,north]),sums/norm


def batch(masks,maps,u,v):
    j,col,row,d=addresses(u,v)
    n=len(u)
    b=d['ring']
    safe,clean=masks_at(masks,col,row)
    ok=flags(n,j,b,safe,clean)
    args=weights(n,j,d)
    result=[]
    profile=[]
    for im,scale in zip(maps,SCALES,strict=True):
        z=im[row.clip(0,NY-1),col].astype(float)*scale
        if not np.isfinite(z[safe]).all():
            raise ArithmeticError('nonfinite science data inside footprint')
        z[~safe]=0.
        value,ring=quantify(z,*args,d['area'],b<3)
        result.append(value)
        profile.append(ring)
    return dict(flags=ok,value=np.stack(result,axis=1),
                radial=np.stack(profile,axis=1),area=args[0])


def measure(t,k,masks,maps):
    a,b=OFFSETS[k]
    u=(t.x.values.astype(int)+a)%NX
    v=t.y.values.astype(int)+b
    use=np.flatnonzero((v>=0)&(v<NY))
    order=use[np.argsort(v[use],kind='stable')]
    out={'component':t.component.values}
    for i in range(0,len(order),288):
        j=order[i:i+288]
        data=batch(masks,maps,u[j],v[j])
        for name,values in data.items():
            if k!=0 and name in ('radial','area'):
                continue
            if name not in out:
                out[name]=np.zeros((len(t),*values.shape[1:]),values.dtype)
            out[name][j]=values
    return out


def validate(d,t,k):
    n=len(t)
    flag=d['flags']
    assert flag.shape==(n,len(FLAGS)) and flag.dtype==bool
    assert d['value'].shape==(n,len(MAPS),len(VALUES))
    np.testing.assert_array_equal(d['component'],t.component.values)
    np.testing.assert_array_equal(flag[:,1],flag[:,0]&flag[:,3])
    assert not (flag[:,2]&~flag[:,0]).any()
    assert not (flag[:,1]&~flag[:,4]).any()
    assert not (flag[:,5]&~flag[:,1]).any()
    if not k:
        assert d['radial'].shape==(n,len(MAPS),BINS) and (d['area']>0.).all()
        assert not flag[:,2].any()
    if not all(np.isfinite(v).all() for v in d.values()):
        raise ArithmeticError('nonfinite cache')


def collect(read_only=True):
    t=selection()
    stamp=signature(Path(__file__),Path(c.__file__),pr.DATA/'checksums.json',
          pr.DATA/'sources.json',x.FILES,MAPS,OFFSETS,t[['component','x','y']].values)
    paths=[BASE/(name+'.npz') for name in LABELS]
    need=any(not path.exists() for path in paths)
    if read_only and need:
        raise ValueError('run microwave_extract first')
    out=[]
    with ExitStack() as stack:
        if need:
            pr.check_inputs(x.FILES+MAPS)
            masks,maps=images(stack)
        for k,path in enumerate(paths):
            def create():
                d=measure(t,k,masks,maps)
                validate(d,t,k)
                return d
            d=pr.cached(path,signature(stamp,k),create)
            validate(d,t,k)
            out.append(d)
            if not read_only:
                print(LABELS[k],len(t),d['flags'].sum(axis=0),path.stat().st_size,flush=True)
    return t,out


if __name__=='__main__':
    collect(False)
