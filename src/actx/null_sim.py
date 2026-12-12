"""Numerical validation of the compact pair filter on native X-ray and ACT geometry."""
from functools import lru_cache
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.special import ive,roots_legendre
from .angular_null import radial,noise_ratio,combine,compensate,ring_components
from .aperture import H
from .catalog import table
from .measure import R,read_sample
from .crowding import neighbors
from .projection_tests import companion
from .photons import centers,read,measurement,FWHM
from .superposition import psf_model
from .geometry import car_xy,destination,vector,sample,modes
from .fetch import raw,DERIVED,ROOT


def primary(a,variant='baseline'):
    p=neighbors(a)
    ct,near=companion(p,len(a))
    out=centers(a)
    out['delta']=near.r.values/H
    out['phi']=near.phi.values
    out['other']=np.bincount(p.i[p.r<=3.],minlength=len(a))-ct
    out['dz']=near.dz.values
    out['companion_id']=near.neighbor.values
    out['companion_z']=near.z.values
    out['companion_type']=near.redshift_type.values
    out['companion_names']=near['name'].values
    masks=read(a,variant)
    out['masked']=1-masks.mean_coverage
    return out.loc[(ct==1)&(masks.reason=='ok')]


@lru_cache(maxsize=1)
def header():
    return fits.getheader(raw('y'),0)


def grid(b):
    """ACT pixel positions and exact bilinear samples for the nominal sky ring operator."""
    ra,dec,theta=b.RA_XFIT,b.DEC_XFIT,b.theta
    phi=np.arange(128)*2*np.pi/128
    a,d=destination(ra,dec,R[:,None]*theta,phi)
    h=header()
    x,y=car_xy(h,a,d)
    x0,y0=car_xy(h,ra,dec)
    nx=h['NAXIS1']
    dx=(x-x0+nx/2)%nx-nx/2
    i=int(np.floor(x0+dx.min()))-1
    j=int(np.floor(y.min()))-1
    x=x0+dx-i
    y=y-j
    a=h['CRVAL1']+(np.arange(int(x.max())+3)+i+1-h['CRPIX1'])*h['CDELT1']
    d=h['CRVAL2']+(np.arange(int(y.max())+3)+j+1-h['CRPIX2'])*h['CDELT2']
    z=vector(ra,dec,a[None,:],d[:,None])/theta
    return z,x,y


def gaussian(z,d,s,widths,fraction,e=0.,angle=0.,psf_e=0.):
    """Unit integrated flux in R500 coordinates. Beam and source aligned for a beam stress test."""
    c=(z-d)*np.exp(-1j*angle)
    a,b=c.real**2,c.imag**2
    out=np.zeros_like(a)
    for sig,amp in zip(widths,fraction):
        q=(s*(1+e))**2+(sig*(1+psf_e))**2
        t=(s*(1-e))**2+(sig*(1-psf_e))**2
        out+=amp*np.exp(-.5*(a/q+b/t))/(2*np.pi*np.sqrt(q*t))
    return out


def spin_samples(b,device):
    if device=='x':
        meta,(idx,k,z,area,n,e,vis)=measurement(b.name,b,return_pixels=True)
        z=z.ravel()[idx]
        a=area.ravel()[idx]
        mat=a[:,None]*compensate(z,a)
        s,w=psf_model()
        def eval_op(f):
            return f@mat
        return z,s/b.theta,w,eval_op
    z,x,y=grid(b)
    def eval_op(f):
        return ring_components(modes(sample(f,x,y),4))
    return z,[1.6/(FWHM*b.theta)],[1.],eval_op


def models(b):
    # Intrinsic widths and shifts here in R500 units.
    rng=np.random.default_rng(19278+b.name)
    angle,offset,bangle=rng.uniform(0.,2*np.pi,3)
    center=b.delta*H
    for tag,size in [('core',.065),('moderate',.20),('broad',.45)]:
        yield tag,center,size,0.,0.,0.
    for err in [.02,.05,.10]:
        yield f'position_{err}',center+err*np.exp(1j*offset),.20,0.,0.,0.
    yield 'ell_neighbor',center,.20,.2,angle,0.
    yield 'beam_stress',center,.20,0.,bangle,.05
    yield 'host_round',0.,.24,0.,0.,0.
    yield 'host_shift',.05*np.exp(1j*offset),.24,0.,0.,0.
    for e in [.01,.10,.25]:
        yield f'host_{e}',0.,.24,e,0.,0.
    yield 'host_oblique',0.,.24,.10,np.pi/4,0.


def simulate(item):
    i,b=item
    rows=[]
    for key in ['x','y']:
        z,s,w,op=spin_samples(b,key)
        rot=np.exp(1j*b.phi)
        for tag,center,sig,e,ang,pe in models(b):
            f=gaussian(z,center*rot,sig,s,w,e,b.phi+ang,pe)
            v=op(f)
            q=v[0]*np.exp(-2j*b.phi)
            k=combine(v,b.delta,b.phi)
            opp=combine(v,-b.delta,b.phi)
            rows.append(dict(i=i,device=key,field=tag,delta=b.delta,masked=b.masked,
                             ref=q.real,ref_orth=q.imag,null=k.real,null_orth=k.imag,
                             opposite=opp.real,opposite_orth=opp.imag))
    return rows


def analytic():
    """Compare the analytic angular integral of circular Gaussians with the continuum null."""
    x,w=roots_legendre(100)
    out=[]
    for d in [.02,.15,.35,.5,.8,1.,1.4,2.]:
        for s in [.005,.02,.06,.1,.20,.35,.5,1.,2.]:
            l=max(0.,d-12*s)
            r=min(1.,d+12*s)
            if l>=r:
                continue
            t=(l+r+(r-l)*x)/2
            v=ive(np.arange(2,5)[None,:],(t*d/s**2)[:,None])
            val=(w*t*np.exp(-.5*((t-d)/s)**2)*(r-l)/(2*s**2))@(v*radial(t))
            out.append(dict(delta=d,width=s,ref=val[0],null=combine(val,d).real,
                            opposite=combine(val,-d).real,noise_ratio=noise_ratio(d)))
    return pd.DataFrame(out)


def summarize(df):
    rows=[]
    for (device,tag),t in df.groupby(['device','field']):
        for group,sel in [('all',np.ones(len(t),bool)),('masked',t.masked>.03),('clear',t.masked<.003)]:
            a=t[sel]
            if len(a)<3:
                continue
            row=dict(device=device,field=tag,group=group,n=len(a))
            for name in ['ref','null','opposite']:
                z=a[name].values+1j*a[name+'_orth'].values
                row[name]=z.real.mean()
                row[name+'_orth']=z.imag.mean()
                row[name+'_rms']=np.sqrt(np.mean(abs(z)**2))
                row[name+'_max']=np.max(abs(z))
            row['rms_ratio']=row['null_rms']/row['ref_rms']
            rows.append(row)
    return pd.DataFrame(rows)


def main():
    f=analytic()
    print('Maximum absolute residual for',len(f),'continuum Gaussian models',abs(f.null).max(),flush=True)
    f.to_csv(ROOT/'results/null_analytic.csv',index=False,float_format='%.10g')
    b=primary(read_sample())
    print('Geometry count',len(b),'variance ratio percentiles',np.quantile(noise_ratio(b.delta),[.05,.5,.95]),flush=True)
    with ProcessPoolExecutor(max_workers=5) as pool:
        trials=list(pool.map(simulate,b.iterrows(),chunksize=3))
    df=pd.DataFrame([row for item in trials for row in item])
    df.to_csv(DERIVED/'null_trials.csv',index=False)
    out=summarize(df)
    out.to_csv(ROOT/'results/null_sim.csv',index=False,float_format='%.10g')
    print(out[out.group=='all'][['device','field','ref_rms','null_rms','rms_ratio','null','null_orth']].round(7).to_string(index=False))


if __name__=='__main__':
    main()
