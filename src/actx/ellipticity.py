"""First-order shear response for a radial field convolved by a circular Gaussian.

Given F = G_s * I, shear along the x axis by infinitesimal e before blurring.
Then C2/e = -r F' - s²(F'' - F'/r). Integrate by parts in a radial window
that vanishes with its derivative at both edges to avoid differentiating data.
"""
import numpy as np
from scipy.interpolate import CubicSpline
import pandas as pd
from .measure import read_sample,load,R
from .inference import phase,weight,ratio_se,group_sum,block_draws
from .fetch import ROOT


def beam_sigma(df, interp=True):
    """Gaussian-equivalent sigma / theta500. Bilinear interpolation is a tent kernel."""
    beam=.5*1.6/np.sqrt(2*np.log(2))
    pixel=.5
    extra=pixel**2*(1+np.cos(np.deg2rad(df.DEC_XFIT.to_numpy()))**2)/12 if interp else 0
    return np.sqrt(beam**2+extra)/df.theta.to_numpy()


def e2_response(c,window,sigma,r=R):
    """Aligned C2, apparent and Gaussian-corrected shear responses."""
    lo,hi=window
    # Subdivide for quadrature, keeping the filters linear in measured bins.
    # Reflect the even modes across the origin. No new sky information is added.
    fine=(np.arange(8*len(r))+.5)*(r[1]-r[0])/8
    x=np.r_[-r[2::-1],r]
    m0=CubicSpline(x,np.c_[c[:,2::-1,0].real,c[:,:,0].real],axis=1)(fine)
    m2=CubicSpline(x,np.c_[c[:,2::-1,2],c[:,:,2]],axis=1)(fine)
    r=fine
    edges=np.r_[r[0]-(r[1]-r[0])/2,(r[1:]+r[:-1])/2,r[-1]+(r[-1]-r[-2])/2]
    # v = r sin². The beam term by parts is the derivative of v'+v/r.
    x=np.clip((edges-lo)/(hi-lo),0,1)*np.pi
    q=np.sin(x)**2
    dq=np.sin(2*x)*np.pi/(hi-lo)
    area=r*np.sin(np.clip((r-lo)/(hi-lo),0,1)*np.pi)**2
    norm=area.sum()
    dr=np.diff(edges)
    unblurred=(m0@(np.diff(edges**2*q)/dr))/norm
    response=unblurred-sigma**2*(m0@(np.diff(2*q+edges*dq)/dr))/norm
    return m2@area/norm,unblurred,response


def radial_fit(df,c,variant,custom_weight=None,interp=True):
    """Never take per-object ratios. Report a stack response and its denominator."""
    a=phase(df,'ELLIPTICITY')
    w=weight(df) if custom_weight is None else custom_weight
    s=beam_sigma(df,interp)
    block=df.block.to_numpy()
    estimates=[]
    widths=[(.0,.5),(.3,.8),(.5,1.3),(.8,1.8),(.0,1.3)]
    all_boot=[]
    for bounds in widths:
        z,raw,resp=e2_response(c,bounds,s)
        p=(z*a.conj()).real
        e,de=ratio_se(w*p,w*resp,block)
        ap,dap=ratio_se(w*p,w*raw,block)
        u,su=ratio_se(w*resp,w,block)
        boot=block_draws(group_sum(np.column_stack([w*p,w*resp]),block),draws=4999,seed=842,sign=False)
        eb=boot[:,0]/boot[:,1]
        all_boot.append(eb)
        estimates.append(dict(group=variant,n=len(df),inner=bounds[0],outer=bounds[1],
                              value=e,se=de,apparent=ap,apparent_se=dap,response=u,response_se=su,
                              low=np.quantile(eb,.025),high=np.quantile(eb,.975)))
    delta=all_boot[2]-all_boot[0]
    contrast=dict(group=variant,n=len(df),diff=estimates[2]['value']-estimates[0]['value'],
                  se=delta.std(ddof=1),low=np.quantile(delta,.025),high=np.quantile(delta,.975))
    return estimates,contrast


def main():
    a=read_sample()
    c=load('y',a)
    rows,contrasts=[],[]
    for name,idx in [('all',np.ones(len(a),bool)),('resolved',a.theta>=5),
                     ('small',a.theta<5),('bright',a.CTS500>=200),('faint',a.CTS500<200),
                     ('elongated',a.ELLIPTICITY<.6),('rounder',a.ELLIPTICITY>=.6),
                     ('z_low',a.BEST_Z<.2),('z_high',a.BEST_Z>=.2),
                     ('x_clean',(a.EXT_LIKE>6)&(a.DET_LIKE_0>40)&(a.PCONT<.05))]:
        r,d=radial_fit(a.loc[idx],c[idx],name)
        rows+=r
        contrasts.append(d)
    for key in ['y_detect','y_cubic','cib']:
        r,d=radial_fit(a,load(key,a),key,interp=key!='y_cubic')
        rows+=r
        contrasts.append(d)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/ellipticity.csv',index=False,float_format='%.10g')
    pd.DataFrame(contrasts).to_csv(ROOT/'results/ellipticity_contrast.csv',index=False,float_format='%.10g')
    print(out[out.group=='all'].round(4).to_string(index=False))
    print(pd.DataFrame(contrasts).round(4).to_string(index=False))


if __name__=='__main__':
    main()
