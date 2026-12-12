"""Analytic circular-superposition experiment for neighbor-sensitive X-ray and SZ statistics.

Catalog radii, masses, positions and count rates are uncertain and correlated with the
imaging. These are deliberately *forward* projections, not source separation.
"""
import hashlib
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.special import ive,roots_legendre
from scipy.spatial import cKDTree
from .aperture import H,radial
from .catalog import table,r500_arcmin
from .centering_mock import SIGMA_X,FLUX
from .crowding import neighbors,classes,weights
from .ellipticity import beam_sigma
from .empirical import radial_profile,target
from .fetch import ROOT,DERIVED
from .higher_analysis import data
from .higher_photons import MODES,q
from .inference import weight,ratio_se,group_sum
from .measure import read_sample
from .photons import read
from .psf_response import GRID
from .response_ratio import signal
from .ratios import estimate
from .robustness import xyz


def augment(p,a):
    """All measured neighbors enter the axis tests. Templates require valid scalar properties."""
    p=p.copy()
    with table('xray') as t:
        for k in ['M500','R500','PCONT','EXT_LIKE']:
            p[k]=t[k][p.j].astype(float)
    p['theta']=r500_arcmin(p.z.values,p.R500.values)
    p['size_ratio']=p.theta/a.theta.values[p.i]
    p['amp_ratio']=p.cts/p.exp*(a.EXP/a.CTS500).values[p.i]
    p['good']=(p.M500>0)&(p.theta>0)&(p.amp_ratio>0)
    return p


@lru_cache(maxsize=4)
def psf_model(label='catalog'):
    t=pd.read_csv(ROOT/'results/psf_mixture.csv')
    t=t[(t['sample']==label)&(t.fraction>0)]
    return t.sigma_arcsec.values/60,t.fraction.values/t.fraction.values.sum()


def mixture_x(theta,rel,amplitude,scale=1.,sig=SIGMA_X,fraction=FLUX):
    """Circular X-ray components. Normalize intrinsic flux within the neighbor's R500."""
    ps,pc=psf_model()
    s=sig*scale
    fx=fraction/(fraction@(-np.expm1(-.5/s**2)))
    sig2=(s[None,:,None]*rel[:,None,None])**2+(ps[None,None,:]/theta[:,None,None])**2
    flux=fx[None,:,None]*pc[None,None,:]*amplitude[:,None,None]
    return sig2.reshape(len(rel),-1),flux.reshape(len(rel),-1)


def mixture_y(beam,rel,height,scale=1.):
    # Scale the intrinsic width at fixed total integrated signal.
    f=pd.read_csv(ROOT/'results/injection_basis.csv')
    f=f[f.amplitude>0]
    s2=(f.sigma.values*rel[:,None])**2
    return s2*scale**2+beam[:,None]**2,2*np.pi*f.amplitude.values*s2*height[:,None]


@lru_cache(maxsize=8)
def rule(n):
    return roots_legendre(n)


def interval(d,v,lo,hi,n):
    # A fixed grid in radius undersamples compact sources. Follow each Gaussian
    # component and neglect only >10-sigma radial tails.
    t,w=rule(n)
    width=10*np.sqrt(v)
    a=np.maximum(lo,d-width)
    b=np.maximum(a,np.minimum(hi,d+width))
    r=.5*(b+a)+.5*(b-a)*t
    u=r*d/v
    base=.5*(b-a)*w*r/v*np.exp(-.5*(r-d)**2/v)
    return r,u,base


def radial_beam(profiles,sky,r):
    """Interpolate tabulated response arrays for many different quadrature grids."""
    i=np.arange(len(r))[:,None,None]
    f=r/GRID[1]
    k=np.clip(f.astype(int),0,len(GRID)-2)
    out=profiles[i,k]*(1-(f-k))+profiles[i,k+1]*(f-k)
    return out-(r>=1.6)*sky[:,None,None]


def integrate(distance,phi,variance,flux,*,beam=None,emp=None,n=56):
    """Return spin 1 to 4 and the spin-2 monopole response, flat tangent plane.

    For each normalized Gaussian the angular integral is
    exp[-(r-d)^2/(2v)] ive(m,r d/v) exp(i m phi) / v.
    A circular host has exactly vanishing spin for all m>0.
    """
    d=distance[:,None,None]
    v=variance[:,:,None]
    assert np.all(v>0)
    r,u,base=interval(d,v,0.,H,n)
    z=base*flux[:,:,None]
    spins=np.zeros((len(distance),4))
    for j,m in enumerate(MODES):
        k=2*(r/H)**m*(1-(r/H)**2)**4
        spins[:,j]=(z*k*ive(m,u)).sum(axis=(1,2))
    _,u0,ub=radial(r)
    if beam is not None:
        u0+=ub*beam[:,None,None]**2
    if emp is not None:
        u0+=radial_beam(*emp,r)
    response=(z*ive(0,u)*u0).sum(axis=(1,2))
    if emp is not None:
        for lo,hi in [(H,1.6),(1.6,2.)]:
            r,u,base=interval(d,v,lo,hi,24)
            response+=(base*ive(0,u)*radial_beam(*emp,r)*flux[:,:,None]).sum(axis=(1,2))
    return spins*np.exp(1j*phi[:,None]*MODES),response


def components(a,p,xscale=1.,yscale=1.,n=56):
    p=p[p.good].copy()
    i=p.i.to_numpy()
    theta=a.theta.values[i]
    beam=beam_sigma(a)[i]
    rel=p.size_ratio.values
    amp=p.amp_ratio.values
    height=p.M500.values/30*(.3*(1+p.z.values)**3+.7)
    vx,fx=mixture_x(theta,rel,amp,xscale)
    vy,fy=mixture_y(beam,rel,height,yscale)
    prof=np.stack([radial_profile(t)[:,0] for t in theta])
    # target() integrates the constant response that is removed in 1.6–2 R500.
    sky=np.array([target(t[:,None])[1][0] for t in prof])
    xx,yy,rx,ry=[],[],[],[]
    for start in range(0,len(p),48):
        s=slice(start,start+48)
        d,angle=p.r.values[s],p.phi.values[s]
        x,r=integrate(d,angle,vx[s],fx[s],emp=(prof[s],sky[s]),n=n)
        xx.append(x)
        rx.append(r)
        y,r=integrate(d,angle,vy[s],fy[s],beam=beam[s],n=n)
        yy.append(y)
        ry.append(r)
    return tuple(map(np.concatenate,[xx,yy,rx,ry]))


def combined(a,p,products,cut=None):
    active=p[p.good]
    mask=np.ones(len(active),bool) if cut is None else np.asarray(cut)[p.good]
    out=[]
    for z in products:
        total=np.zeros((len(a),*z.shape[1:]),dtype=z.dtype)
        np.add.at(total,active.i.values[mask],z[mask])
        out.append(total)
    return tuple(out)


def folds(b,n=5):
    """Geographic holdouts, excluding any other training target within a degree."""
    f=np.array([int.from_bytes(hashlib.sha256(('sky-'+str(k)).encode()).digest()[:4],'big')%n
                for k in b.block.values])
    v=xyz(b.RA_XFIT.values,b.DEC_XFIT.values)
    train=np.zeros((n,len(b)),bool)
    for j in range(n):
        train[j]=(f!=j)&(cKDTree(v[f==j]).query(v)[0]>2*np.sin(np.pi/360))
    return f,train


def fit_slopes(x,xp,w,f,tr):
    # Complex least squares with a real scalar coefficient separately at each spin.
    # No mean subtraction. Isotropic noise has zero expected angular modes.
    num=tr.astype(float)@(w[:,None]*(x*xp.conj()).real)
    den=tr.astype(float)@(w[:,None]*abs(xp)**2)
    return (num/den)[f]


def residual_ratio(d,x,y,ux,uy):
    """Template-subtracted pair products. Same-photon subtraction remains unchanged."""
    a=d.A.values-2*(x*d.x.values.conj()).real+abs(x)**2
    b=d.B.values-d.rx.values*x.conj()-d.x.values.conj()*ux+ux*x.conj()
    return (d.y.values-y)*b,(d.ry.values-uy)*a


def model_rows(a,b,X,Y,proj,groups,ww,meta,d,kind,which):
    xp,yp,rx,ry=(u[b.index] for u in proj)
    f,tr=folds(b)
    ratios=[]
    rows=[]
    scale=[]
    for label,v in ww.items():
        wr=v[b.index]
        w=weight(b)
        if label=='conditional':
            w=w*b.CTS500.values/meta.n_used.values[b.index]
        gx=fit_slopes(X,xp,w,f,tr)
        gy=fit_slopes(Y,yp,w,f,tr)
        for k in range(5):
            for j in range(4):
                scale.append(dict(model=kind,weight=label,m=j+1,fold=k,ntrain=tr[k].sum(),ntest=(f==k).sum(),
                                  gain_x=gx[f==k,j][0],gain_y=gy[f==k,j][0]))
        for tag in which:
            sx,sy=(gx,gy) if tag=='fit' else (np.ones_like(gx)*float(tag),np.ones_like(gy)*float(tag))
            x,y=xp*sx,yp*sy
            num,den=residual_ratio(d,x[:,1],y[:,1],rx*sx[:,1],ry*sy[:,1])
            for g in ['all','inside','outside','compatible','discordant','isolated']:
                mask=groups[g][b.index]
                block=b.block.values[mask]
                info=estimate(num.real[mask],den[mask],wr[mask],block)
                info['cross'],info['cross_se']=ratio_se(wr[mask]*num.imag[mask],wr[mask]*den[mask],block)
                ratios.append(dict(model=kind,weight=label,group=g,scale=tag,**info))
                for j in range(4):
                    xx,yy,tx,ty=(z[mask,j] for z in [X,Y,x,y])
                    s=w[mask]
                    row=dict(model=kind,weight=label,group=g,scale=tag,m=j+1,n=mask.sum())
                    for field,z in [('observed',xx.conj()*yy),('template',tx.conj()*ty),
                                    ('xpred',tx.conj()*yy),('ypred',xx.conj()*ty),
                                    ('residual',(xx-tx).conj()*(yy-ty)),
                                    ('removed',xx.conj()*yy-(xx-tx).conj()*(yy-ty)),
                                    ('xtotal',abs(xx)**2),('ytotal',abs(yy)**2),
                                    ('xerror',abs(xx-tx)**2),('yerror',abs(yy-ty)**2)]:
                        row[field],row[field+'_se']=ratio_se(s*z.real,s,block)
                    rows.append(row)
    return rows,ratios,scale


def main():
    a=read_sample()
    p=augment(neighbors(a),a)
    b,X,A,L,Y=data(a)
    meta=read(a)
    d=signal(a,emp='catalog')
    assert np.array_equal(a.index[d.valid],b.index)
    assert np.allclose(d.x.values[b.index],X[:,1]) and np.allclose(d.y.values[b.index],Y[:,1])
    groups=classes(a,p)
    ww=weights(a,meta)
    rr,dd,ss=[],[],[]
    p.to_csv(DERIVED/'neighbor_properties.csv',index=False)
    print('Modeled pairs',p.good.sum(),len(p),'inside',((p.r<=H)&p.good).sum(),(p.r<=H).sum(),flush=True)
    for kind,scale in [('catalog',1.),('narrow',.75),('broad',1.3)]:
        result=components(a,p,xscale=scale,yscale=scale)
        if kind=='catalog':
            np.savez(DERIVED/'radial_neighbors.npz',ix=p.index[p.good],X=result[0],Y=result[1],rx=result[2],ry=result[3])
        for label,cut in [(kind,None)]+([('interior',p.r<=H),('quality',p.PCONT<=.1)] if scale==1 else []):
            proj=combined(a,p,result,cut)
            how=['1','fit']+(['0','0.5','1.5'] if label=='catalog' else [])
            r,u,s=model_rows(a,b,X,Y,proj,groups,ww,meta,d.loc[b.index],label,how)
            rr+=r
            dd+=u
            ss+=s
        print('Finished',kind,flush=True)
    t=pd.DataFrame(rr)
    out=pd.DataFrame(dd)
    for file,df in [('radial_covariance',t),('radial_ratio',out),('radial_calibration',pd.DataFrame(ss))]:
        df.to_csv(ROOT/'results'/f'{file}.csv',index=False,float_format='%.10g')
    print(t[(t.model=='catalog')&(t.weight=='catalog')&(t.group=='all')&t.scale.isin(['1','fit'])][
        ['m','scale','observed','template','xpred','ypred','residual','residual_se','removed_se']].round(7).to_string(index=False))
    print(out[(out.model=='catalog')&(out.group=='all')][
        ['weight','scale','alpha','se','set95','left','right','den','den_se']].round(6).to_string(index=False))


if __name__=='__main__':
    main()
