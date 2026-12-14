"""Z118. Directional power of clean native ACT strips and leakage controls."""
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import SkyCoord
from . import act_filter_native as a

im=a.im
BANDS=np.arange(500,21001,500)
DEC={'north':(-40,-25),'south':(-55,-40)}
DIRECTIONS=['east','north']
GNP=SkyCoord(0.,90.,unit='deg',frame='galactic').icrs
STRIDE=36


def strips(area,direction,n):
    """Native row or column strips, centered in the available coordinate ranges."""
    lower,upper=DEC[area]
    lim=7560+120*np.array([lower,upper])
    def points(lo,hi,step):
        count=(hi-lo)//step
        return lo+(hi-lo-count*step)//2+np.arange(count)*step
    east=direction=='east'
    x=points(0,im.NX,n if east else STRIDE)
    y=points(*lim,STRIDE if east else n)
    u,v=np.meshgrid(x,y)
    u=u.ravel()[:,None]+(np.arange(n) if east else STRIDE//2)
    v=v.ravel()[:,None]+(STRIDE//2 if east else np.arange(n))
    u,v=np.broadcast_arrays(u,v)
    lat=(v-7559.5)*im.STEP
    lon=(21600.-u)*im.STEP
    sin_b=np.sin(lat)*np.sin(GNP.dec.rad)+np.cos(lat)*np.cos(GNP.dec.rad)*np.cos(lon-GNP.ra.rad)
    clean=(abs(sin_b)>np.sin(np.deg2rad(20.))).all(axis=1)
    step=im.STEP*(np.cos(lat[:,0]) if east else np.ones(len(u)))
    if v.min()<lim[0] or v.max()>=lim[1] or u.min()<0 or u.max()>=im.NX:
        raise ValueError('placement')
    return u,v,clean,step


def sample(masks,maps,u,v,clean):
    valid=np.zeros(len(u),bool)
    index=np.flatnonzero(clean)
    data=np.zeros((len(u),len(a.MAPS),u.shape[1]),dtype=np.float32)
    for start in range(0,len(index),160):
        j=index[start:start+160]
        g=im.masks_at(masks,u[j],v[j])[1].all(axis=1)
        ids=j[g]
        valid[ids]=True
        for k,layer in enumerate(maps):
            data[ids,k]=layer[v[ids],u[ids]]
    return valid,data[valid]


def spectrum(x,delta,degree):
    """One-sided density in angular wavenumber for a 1D projection."""
    n=x.shape[-1]
    if n%2 or np.any(delta<=0.) or not np.isfinite(x).all():
        raise ValueError('spectrum')
    window=np.sin((np.arange(n)+.5)*np.pi/n)**degree
    v=x-(x@window/window.sum())[:,None]
    h=np.fft.rfft(v*window,axis=1)
    p=abs(h)**2*(2.*delta/(window@window))[:,None]
    p[:,[0,-1]]*=.5
    ell=2.*np.pi*np.fft.rfftfreq(n)[None,:]/delta[:,None]
    index=np.searchsorted(BANDS,ell,side='right')-1
    good=(index>=0)&(index<len(BANDS)-1)
    ident=(index+(len(BANDS)-1)*np.arange(len(x))[:,None])[good]
    hits=np.bincount(ident,minlength=len(x)*(len(BANDS)-1))
    if hits.min()<1:
        raise ValueError('empty frequency bin')
    binned=(np.bincount(ident,weights=p[good])/hits).reshape(len(x),-1)
    return binned,p


def summary(spec,meta):
    avg=spec.mean(axis=0)
    p10,med,p90=np.quantile(spec,[.1,.5,.9],axis=0)
    ref=np.mean(med[(BANDS[:-1]>=1500)&(BANDS[:-1]<3000)])
    if ref<=0. or not np.all(np.isfinite(spec)):
        raise ValueError('invalid spectrum')
    rows=[dict(**meta,lo=low,hi=low+500,median=x,p10=p10[j],p90=p90[j],
             relative=x/ref,mean=avg[j]) for j,(low,x) in enumerate(zip(BANDS[:-1],med,strict=True))]
    end={}
    for attenuation in [2,4,6,8,10]:
        good=BANDS[1:][med/ref>=10.**(-attenuation)]
        end[f'e{attenuation}']=int(good.max()) if len(good)>0 else 0
    return rows,dict(**meta,ref=ref,**end)


def synthetic():
    """Band-limited 1D noise with an added constant, plus white controls."""
    rng=np.random.default_rng(1183701)
    results=[]
    for n in [512,768]:
        step=im.STEP*rng.uniform(.58,1.,size=384)
        x=rng.normal(size=(len(step),n))
        h=np.fft.rfft(x,axis=1)
        ell=2.*np.pi*np.fft.rfftfreq(n)[None]/step[:,None]
        for limit in [4000,11000,17000,50000]:
            y=np.fft.irfft(h*(ell<limit),n=n,axis=1)
            for degree in [4,8]:
                tab,_=spectrum(y+20.,step,degree)
                meta=dict(n=n,limit=limit,degree=degree,strips=len(x))
                rows,_=summary(tab,meta)
                results+=rows
    return results


def run():
    a.pr.check_inputs(a.z.a.e.FILES+a.MAPS)
    rows,edge=[],[]
    with ExitStack() as stack:
        masks,maps=im.images(stack)
        for area in DEC:
            for direction in DIRECTIONS:
                for n in [512,768]:
                    u,v,clean,step=strips(area,direction,n)
                    valid,data=sample(masks,maps,u,v,clean)
                    print(area,direction,n,len(clean),clean.sum(),valid.sum(),flush=True)
                    for j,layer in enumerate(a.MAPS):
                        x=data[:,j].astype(float)*im.SCALES[j]
                        for degree in ([8,4] if n==512 else [8]):
                            meta=dict(area=area,direction=direction,layer=layer,n=n,degree=degree,
                                      attempted=len(clean),latitude=clean.sum(),strips=valid.sum())
                            spec,_=spectrum(x,step[valid],degree)
                            r,m=summary(spec,meta)
                            rows+=r
                            edge.append(m)
    a.write('strips_main',rows)
    a.write('strips_tail',edge)
    a.write('strips_synthetic',synthetic())


if __name__=='__main__':
    run()
