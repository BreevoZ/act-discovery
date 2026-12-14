"""Z57c. Half-integer centers admit exact pixel pairs on the retained sky."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
from . import microwave_axis_match as g
from .compact import signature

h,e,p=g.h,g.e,g.p
m,a=h.m,h.a
BASE=m.BASE/'reflected'
SHIFTS=[-1,0,1]
LOW=[4.,5.,6.,4.5]
KEYS=['difference','temperature','mock','bound','pairs']
WIDTH=40
HEIGHT=19


def local(site):
    r,_,_,lat,row,col=h.positions(site,True,WIDTH,HEIGHT)
    i,j=np.nonzero((r>=4.)&(r<8.))
    key=np.full(r.shape,-1,dtype=int)
    key[i,j]=np.arange(len(i))
    return dict(i=i,u=col[i,j],v=row[i,j],area=np.cos(lat[i,j]),key=key,site=site)


def delta(u,x):
    return (u-x+m.NX//2)%m.NX-m.NX//2


def directions(layout,origin):
    x,y=origin[layout['i']].T
    lat=(layout['v']+.5-7560.)*m.STEP
    d,w,n=a.distance((y-7560.)*m.STEP,lat,delta(layout['u'],x)*m.STEP)
    r=2.*np.arcsin(np.sqrt(d)/2.)/m.ARCMIN
    r=np.where(abs(2*r-np.rint(2*r))<2.e-9,np.rint(2*r)/2.,r)
    norm=np.hypot(w,n)
    return r,w/norm,n/norm


def mirror(layout,origin,axis):
    """Return each pair once. The lookup table contains only common-annulus pixels."""
    i,u,v=layout['i'],layout['u'],layout['v']
    x,y=origin[i].T
    if axis==0:
        keep=delta(u,x)>0.
        u=(2*x-u)%m.NX
    else:
        keep=v+.5>y
        v=2*y-1.-v
    site=layout['site']
    du=delta(u,np.floor(site[i,0]))+WIDTH
    dv=v-np.floor(site[i,1])+HEIGHT
    if (np.any(du%1.) or np.any(dv%1.) or np.any((du<0)|(du>2*WIDTH)) or
        np.any((dv<0)|(dv>2*HEIGHT))):
        raise ArithmeticError('noninteger or truncated reflection')
    target=layout['key'][i,(dv*(2*WIDTH+1)+du).astype(int)]
    j=np.flatnonzero(keep&(target>=0))
    return j,target[j]


def operator(layout,origin,axis):
    r,*unit=directions(layout,origin)
    t=unit[axis]
    i,j=mirror(layout,origin,axis)
    w=layout['area']
    if axis==0:
        np.testing.assert_allclose(r[i],r[j],rtol=0.,atol=1.e-12)
    for low in LOW:
        ok=(r[i]>=low)&(r[j]>=low)&(r[i]<low+1.)&(r[j]<low+1.)
        z,b=i[ok],j[ok]
        k=layout['i'][z]
        dt=t[z]-t[b]
        coeff=dt*np.sqrt(w[z]*w[b])
        den=np.bincount(k,coeff*dt,minlength=len(origin))
        if den.min()<=4.:
            raise ArithmeticError('symmetric support')
        coeff/=den[k]
        gap=abs(r[z]-r[b])
        yield k,z,b,coeff,np.bincount(k,abs(coeff)*gap),np.bincount(k)


def bump(r):
    return np.exp(-.5*((r-5.)/.65)**2)


def batch(site,sign,masks,maps):
    layout=local(site)
    u,v=layout['u'],layout['v']
    if not m.masks_at(masks,u,v)[1].all():
        raise ValueError('excluded pixel')
    idx=v,u
    y,t,b,_=maps
    difference=(y[idx].astype(float)-b[idx].astype(float))*1.e6
    temp=t[idx].astype(float)
    truth=site+.5*sign
    mock=bump(directions(layout,truth)[0])
    out=np.empty((len(site),len(SHIFTS),len(LOW),2,len(KEYS)))
    for z,shift in enumerate(SHIFTS):
        origin=site+(.5*shift)*sign
        for axis in range(2):
            for j,(k,left,right,weight,gap,n) in enumerate(operator(layout,origin,axis)):
                def apply(v):
                    return np.bincount(k,weight*(v[left]-v[right]))
                out[:,z,j,axis]=np.column_stack([apply(difference),apply(temp),apply(mock),gap,n])
    if np.max(abs(out[:,2,:,:,2])-out[:,2,:,:,3])>1.e-11:
        raise ArithmeticError('radial response exceeds bound')
    return out


def reduce(site,sign,masks,maps):
    order=np.argsort(site[:,1],kind='stable')
    z=np.empty((len(site),len(SHIFTS),len(LOW),2,len(KEYS)))
    for i in range(0,len(order),96):
        j=order[i:i+96]
        z[j]=batch(site[j],sign[j],masks,maps)
    if not np.isfinite(z).all():
        raise ArithmeticError('nonfinite response')
    return dict(value=z)


def build(site,sign):
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        return reduce(site,sign,masks,maps)


def collect(tag,kind,read_only=True):
    info=g.inputs(tag,kind)
    site,sign=info['position'],info['sgn']
    key=signature(Path(__file__),Path(h.__file__),Path(g.__file__),Path(a.__file__),
           Path(m.__file__),m.pr.DATA/'checksums.json',m.pr.DATA/'sources.json',tag,kind,site,sign)
    path=BASE/(tag+'_'+kind+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_reflection_pixel first')
    result=m.pr.cached(path,key,lambda:build(site,sign))
    if not read_only:
        print(tag,kind,len(site),path.stat().st_size,flush=True)
    return info,result['value']


def run():
    rows=[]
    for tag in p.q.rp.TAGS:
        for kind in ['A','B']:
            d,z=collect(tag,kind,False)
            for j,low in enumerate(LOW):
                for k,axis in enumerate(g.AXES):
                    v=z[:,2,j,k]
                    rows.append(dict(tag=tag,group=kind,axis=axis,low=low,fields=len(v),
                        min_pairs=v[:,4].min(),mean_pairs=v[:,4].mean(),
                        peak_mock=abs(v[:,2]).max(),peak_bound=v[:,3].max()))
    a.h.write('reflection_support',rows)


if __name__=='__main__':
    run()
