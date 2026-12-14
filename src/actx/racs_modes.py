"""Z96. Compensated, finite-support Slepian windows on a spherical cap."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import legvander,leggauss,legval
from scipy.linalg import null_space
from .geometry import ARCMIN
from .compact import ROOT,write_csv

R=9.60
D=2.*np.sin(.5*R*ARCMIN)**2
FWHM=1.6
BANDS={'low':(1,3300),'mid':(4200,9300),'high':(10000,15000)}
L_MAX=21000
BINS=[0,1000,2000,3000,3301,4000,4200,5000,6000,7000,8000,9301,10000,11000,13000,15001,17001,21001]


def write(tag,rows):
    write_csv(ROOT/'results'/('racs_modes_'+tag+'.csv'),pd.DataFrame(rows))


def coordinate(theta):
    """theta in arcmin. Stable even at the cap pole."""
    return 2.*np.sin(theta*ARCMIN/2.)**2/D


def radius(x):
    return 2.*np.arcsin(np.sqrt(x*(D/2.)))/ARCMIN


def profile(theta,width=FWHM):
    return np.exp(-4.*np.log(2.)*(theta/width)**2)


def spectrum(ell,width=FWHM):
    sigma=width*ARCMIN/np.sqrt(8.*np.log(2.))
    y=(2.*ell+1.)*np.exp(-.5*ell*(ell+1.)*sigma**2)
    # Normalize to the full Gaussian peak before any transfer cutoff.
    full=np.arange(54001,dtype=float)
    return y/((2.*full+1.)*np.exp(-.5*full*(full+1.)*sigma**2)).sum()


@lru_cache(maxsize=10)
def offset_spectrum(offset):
    return legvander(np.cos(offset*ARCMIN),L_MAX).reshape(-1)


@dataclass
class Mode:
    c: np.ndarray
    transfer: np.ndarray
    peak: float
    concentration: float
    second: float

    def __call__(self,x):
        return legval(2.*x-1.,self.c)

    def energy(self):
        ell=np.arange(len(self.transfer))
        return .5*D*(2.*ell+1.)*self.transfer**2

    def response(self,limit=L_MAX,width=FWHM,offset=0.):
        ell=np.arange(len(self.transfer))
        shift=offset_spectrum(offset) if offset else 1.
        return np.sum((spectrum(ell,width)*shift*self.transfer)[:limit+1])/self.peak


def design(order=24,count=112):
    """Rayleigh quotient in shifted orthonormal Legendre polynomials.

    Integral in x of w times each zonal P_l is the transfer for an
    aperture averaged over the cap. Its spectral energy is D/2 times
    sum_l (2l+1)*transfer_l^2, for unit input squared norm in x.
    """
    if order<5 or count<order+3:
        raise ValueError('quadrature')
    nodes,weights=leggauss(count)
    x=(1.+nodes)*.5
    weights*=.5
    j=np.arange(order+1)
    scale=np.sqrt(2.*j+1.)
    # Orthogonal to 1 and with value and first derivative zero at x=1.
    restrictions=np.stack([j==0,scale,scale*j*(j+1.)])
    sub=null_space(restrictions/np.linalg.norm(restrictions,axis=1)[:,None])
    coeff=scale[:,None]*sub
    poly=legvander(nodes,order)@coeff
    np.testing.assert_allclose(poly.T@(weights[:,None]*poly),np.eye(order-2),atol=1.e-11)
    ell=np.arange(L_MAX+1)
    matrix=legvander(1.-D*x,L_MAX).T@(weights[:,None]*poly)
    energy=matrix*np.sqrt(D*(ell+.5))[:,None]
    modes={}
    for name,(lo,hi) in BANDS.items():
        block=energy[lo:hi+1]
        values,vectors=np.linalg.eigh(block.T@block)
        v=vectors[:,-1]
        target=weights@(profile(radius(x))*(poly@v))
        if target<0.:
            v=-v
        if abs(target)<1.e-7 or values[-1]>1.+1.e-7:
            raise ValueError('invalid concentration or normalization')
        modes[name]=Mode(coeff@v,matrix@v,abs(target),values[-1],values[-2])
    return modes


def pixel_weights(x,area,group,n,modes):
    """Correct the sampled monopole and Gaussian response at every center."""
    if np.any((x<0.)|(x>1.)) or np.any(area<=0.) or not np.all(np.isfinite(x+area)):
        raise ValueError('invalid local cap')
    def total(v):
        return np.bincount(group,v,minlength=n)
    taper=area*(1.-x)**2
    sums=total(taper)
    if np.any(sums<=0.):
        raise ValueError('empty cap')
    point=profile(radius(x))
    result=[]
    for m in modes.values():
        w=area*m(x)
        w-=taper*(total(w)/sums)[group]
        p=total(w*point)
        if (p<=0.).any():
            raise ValueError('nonpositive discrete gain')
        w/=p[group]
        if abs(total(w)).max()>1.e-10 or abs(total(w*point)-1.).max()>1.e-10:
            raise ArithmeticError('window normalization')
        result.append(w)
    return np.column_stack(result)


def integral_check(mode,count=184):
    """Apply each polynomial directly to a distinct integration grid."""
    q,w=leggauss(count)
    x=.5*(1.+q)
    response=legvander(1.-D*x,L_MAX).T@(.5*w*mode(x))
    return abs(response-mode.transfer).max()


def report(modes):
    rows={key:[] for key in ['design','radial','bands','beam','spectral']}
    ell=np.arange(L_MAX+1)
    for name,mode in modes.items():
        low,high=BANDS[name]
        energy=mode.energy()
        cumulative=energy.cumsum()
        cut=np.rint(np.interp([.05,.5,.95],cumulative,ell)).astype(int)
        rows['design'].append(dict(mode=name,lower=low,upper=high,order=len(mode.c)-1,
                  fraction=mode.concentration,second=mode.second,peak=mode.peak,
                  norm=cumulative[-1],error=integral_check(mode),r05=cut[0],r50=cut[1],r95=cut[2],
                  cutoff3300=mode.response(3300),cutoff4000=mode.response(4000),
                  cutoff9300=mode.response(9300),cutoff11000=mode.response(11000),
                  cutoff17000=mode.response(17000),cutoff_full=mode.response()))
        for lo,hi in zip(BINS[:-1],BINS[1:],strict=True):
            rows['bands'].append(dict(mode=name,lower=lo,upper=hi-1,
                 energy=energy[lo:hi].sum(),gain=(spectrum(ell)*mode.transfer)[lo:hi].sum()/mode.peak))
        for i in range(0,len(ell),25):
            rows['spectral'].append(dict(mode=name,ell=i,transfer=mode.transfer[i]/mode.peak,
                energy=energy[i],accumulated=cumulative[i]))
        for r in np.linspace(0.,R,241):
            x=coordinate(r)
            rows['radial'].append(dict(mode=name,radius=r,value=mode(x),normalized=mode(x)/mode.peak))
        for width in [1.4,1.5,1.55,1.6,1.65,1.7,1.8,2.,2.4,3.,4.]:
            for offset in ([0.,.025,.05,.1,.2,.3,.5,1.,2.,4.] if width==FWHM else [0.]):
                rows['beam'].append(dict(mode=name,width=width,offset=offset,
                    gain=mode.response(17000,width,offset)))
    return rows


def layout(ra,dec):
    """All native CAR pixel centers in the spherical cap, at half-arcminute sampling."""
    if np.any(abs(dec)>62.) or not np.all(np.isfinite(ra+dec)):
        raise ValueError('sky')
    u=((21600.-120.*ra)%43200)[:,None]
    v=(7559.5+120.*dec)[:,None]
    step=ARCMIN/2.
    min_cos=np.cos(np.deg2rad(abs(dec).max())+R*ARCMIN)
    a=int(np.ceil(.5+2.*np.arcsin(np.sin(.5*R*ARCMIN)/min_cos)/step))
    b=int(np.ceil(.5+2.*R))
    col=np.rint(u).astype(int)+np.arange(-a,a+1)
    row=np.rint(v).astype(int)+np.arange(-b,b+1)
    area=np.cos(step*(row-7559.5))
    lon=np.sin(.5*step*(col-u))**2
    lat=np.sin(.5*step*(row-v))**2
    c=np.cos(np.deg2rad(dec))[:,None]*area
    x=(2./D)*(lat[:,:,None]+c[:,:,None]*lon[:,None,:])
    idx,r,t=np.nonzero(x<=1.)
    j=row[idx,r]
    if np.any((j<0)|(j>=10319)) or np.any((r==0)|(r==2*b)|(t==0)|(t==2*a)):
        raise ValueError('truncated cap')
    return idx,col[idx,t]%43200,j,x[idx,r,t],area[idx,r]


def simulation(modes):
    """Change subpixel phase and latitude. Probe several exact zonal harmonics."""
    from scipy.special import eval_legendre
    rng=np.random.default_rng(962210)
    dec=np.repeat(np.array([-55.,-44.,-40.,-31.,-25.,0.]),14)+rng.random(84)/120.
    ra=180.+rng.random(len(dec))/120.
    i,col,row,x,area=layout(ra,dec)
    w=pixel_weights(x,area,i,len(ra),modes)
    rows=[]
    for ell in [0,1000,3000,4000,5500,7400,9500,11000,13000,17000]:
        # Evaluate high degrees at Chebyshev nodes, validate on separate radii.
        poly=np.polynomial.Chebyshev.interpolate(
                 lambda u:eval_legendre(ell,1.-D*u),84,domain=[0.,1.])
        v=poly(x)
        truth=eval_legendre(ell,1.-D*x[::137])
        diff=abs(v[::137]-truth).max()
        if diff>2.e-8:
            raise ArithmeticError('zonal interpolation')
        for h,(name,m) in enumerate(modes.items()):
            r=np.bincount(i,w[:,h]*v)
            goal=m.transfer[ell]/m.peak
            rows.append(dict(mode=name,ell=ell,interpolation=diff,exact=goal,mean=r.mean(),
              min=r.min(),max=r.max(),max_error=abs(r-goal).max()))
    return rows


def run():
    modes=design()
    rows=report(modes)
    rows['pixels']=simulation(modes)
    checks=[]
    for order,n in [(16,88),(20,100),(24,152),(28,160),(32,160)]:
        v=design(order,n)
        for k,m in v.items():
            base=modes[k]
            a,b=m.transfer,base.transfer
            norm=np.sqrt(np.sum(D*(np.arange(len(a))+.5)*(a-b)**2))
            checks.append(dict(mode=k,order=order,count=n,fraction=m.concentration,
                    peak=m.peak,norm_diff=norm,gain_diff=np.max(abs(a/m.peak-b/base.peak))))
    rows['convergence']=checks
    for key,r in rows.items():
        write(key,r)
    print(pd.DataFrame(rows['design']).to_string(index=False))
    print(pd.DataFrame(rows['pixels']).groupby('mode').max_error.max())
    print(pd.DataFrame(checks).query('order>=24').to_string(index=False))


if __name__=='__main__':
    run()
