"""W4a. Pull linear theory back to the fixed angular and spectral pair samples."""
from time import monotonic
import numpy as np
import pandas as pd
from .linear import BIAS,growth,variance,hankel,integral,geometry,basis
from .response_grid import path,read,CHANNELS,SETS,WEIGHTS,SCALES,FINE,EDGES,ARCMIN,FOLDER,atomic,DS,DT
from .edge_estimate import OUT,TERMS

OPTIONS=dict(fiducial=(2.,'fine'),low=(1.,'fine'),high=(5.,'fine'),
             coarse=(2.,'coarse'),no_tail=(2.,'no_tail'))


def coordinates(f,resolution):
    mid=f['midpoint']
    gap=f['gap']
    x=FINE
    if resolution=='coarse':
        # Double the spectral spacings and use the parent angular bins at <=120'.
        mid=(np.floor(mid*(DT/2))+.5)/(DT/2)
        gap=np.sign(gap)*(np.floor(abs(gap)*(DS/2))+.5)/(DS/2)
        x=np.r_[EDGES[:-1],np.arange(140.,720.,20.),900.,np.inf]
    # Area-weighted mean angle in the flat-sky limit. The open bin must be empty.
    lo=x[:-1]
    hi=np.where(np.isfinite(x[1:]),x[1:],x[-2]+100.)
    mean=(2./3.)*(hi**2+hi*lo+lo**2)/(hi+lo)
    theta=mean[np.searchsorted(x,FINE[:-1],side='right')-1]*ARCMIN
    return theta,mid,gap


def contract(x,h,l):
    # l is [weight,region,radial pixel], h is [region,angular bin,angular filter].
    return np.einsum('wrj,rja->rwa',l@np.ascontiguousarray(x.T),h)


def prediction(f,sigma=2.,resolution='fine'):
    h=f['angular'].copy()
    l=np.ascontiguousarray(f['radial'].transpose(2,0,1))
    if abs(h[:,-1]).max()>1.e-10:
        raise ValueError('Nonzero weight beyond the grid')
    if resolution=='no_tail':
        h[:,FINE[:-1]>=120.]=0.
    theta,mid,gap=coordinates(f,resolution)
    s,mu2,d,u,v=geometry(theta,mid,gap)
    a,b,c=basis(s,mu2,d,sigma)
    # Order is bi*bj, bi, bj and constant. Keep the signs of all cross-pair gaps.
    return np.stack([contract(x,h,l) for x in [a,b*v,b*u,c*(u*v)]],axis=-1)


def combine(terms,i,j,bias=BIAS,vel=1.):
    x,y=bias[i],bias[j]
    return terms@np.array([x*y,vel*x,vel*y,vel*vel])


def read_window(tag,pair,data):
    with np.load(path(tag,pair)) as z:
        f={k:z[k] for k in z.files}
    for k,v in [('block',data['block']),('n',data['n']),('weights',WEIGHTS),('theta',FINE),('scales',SCALES)]:
        np.testing.assert_equal(f[k],v)
    return f


def archive(tag):
    return FOLDER/f'rsd_prediction_{tag}.npz'


def validate():
    z=np.arange(0.,1.61,.1)
    D,f=growth(z)
    d=.00001
    slope=(np.log(growth(z+d)[0])-np.log(growth(z-d)[0]))/(-2.*d/(1.+z))
    np.testing.assert_allclose(slope,f,atol=1.e-9)
    pd.DataFrame(dict(z=z,D=D,f=f,sigma8=D*np.sqrt(variance()))).to_csv(
                 OUT/'rsd_growth.csv',index=False,float_format='%.12g')
    s=np.array([3.,15.,25.,45.,60.,80.,103.,113.,200.,440.,990.])
    rows=[]
    for sigma in [1.,2.,5.]:
        for l in [0,2,4]:
            a=hankel(sigma,l)(s)
            b=integral(s,sigma,l)
            np.testing.assert_allclose(a,b,atol=1.e-9)
            rows.append(pd.DataFrame(dict(sigma=sigma,ell=l,s=s,hankel=a,integral=b,diff=a-b)))
    pd.concat(rows).to_csv(OUT/'rsd_integrals.csv',index=False,float_format='%.12g')


def main():
    start=monotonic()
    validate()
    rows=[]
    for tag in SETS:
        data=read(tag)
        y=[]
        for pair,(i,j) in enumerate(CHANNELS):
            f=read_window(tag,pair,data)
            tail=f['angular'][:,FINE[:-1]>=120.]
            rows.append(dict(survey=tag,term=TERMS[pair],groups=len(f['n']),radial_bins=len(f['gap']),
                        error_angle=f['error'][:,0].max(),error_radial=f['error'][:,1].max(),
                        absolute_tail=abs(tail).sum(axis=1).max(),
                        absolute_radial=abs(f['radial']).sum(axis=1).max()))
            # One additional check comparing arbitrary endpoints to the fitted basis is in tests.
            v=np.stack([prediction(f,*spec) for spec in OPTIONS.values()])
            y.append(v)
            print(tag,TERMS[pair],round(monotonic()-start,1),flush=True)
        atomic(archive(tag),block=data['block'],n=data['n'],names=list(OPTIONS),basis=np.stack(y,axis=2))
    pd.DataFrame(rows).to_csv(OUT/'rsd_kernels.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

