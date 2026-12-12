"""Requery the FITS files and use Astropy angles and Hermite polynomials to verify S5 and S5b."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.special import eval_hermitenorm
from astropy.coordinates import angular_separation
from astropy.cosmology import FlatLambdaCDM
from astropy.io import fits
from .pivotal_pairs import INFO
from .robustness import xyz
from .fetch import raw
from .pivotal_analysis import OUT


def query(a):
    # Different search direction. No dependence on the physical pair files.
    targets=cKDTree(xyz(a.ra.values,a.dec.values))
    cosmo=FlatLambdaCDM(70,.3)
    da=cosmo.angular_diameter_distance(a.z.values).value
    pieces=[]
    for cap in ['ngc','sgc']:
        with fits.open(raw('lrg_'+cap),memmap=True) as f:
            for first in range(0,len(f[1].data),250000):
                d=f[1].data[first:first+250000]
                tree=cKDTree(xyz(d['RA'],d['DEC']))
                matches=tree.sparse_distance_matrix(targets,1.65/da.min(),output_type='ndarray')
                i,j=matches['j'],matches['i']
                dr=da[i]*angular_separation(np.radians(a.ra.values[i]),np.radians(a.dec.values[i]),
                                           np.radians(d['RA'][j]),np.radians(d['DEC'][j]))
                keep=(dr>.27)&(dr<1.65)
                pieces.append((i[keep],dr[keep],d['Z'][j[keep]],d['WEIGHT'][j[keep]]))
    i,r,z,w=[np.concatenate(values) for values in zip(*pieces)]
    return i,r,z,w,np.log(cosmo.efunc(a.z.values))


def check(a,query_out):
    i,r,z,w,loge=query_out
    y=np.log10(a.r500.values/a.mass.values**(1./3.))+loge*2./(3.*np.log(10.))
    np.testing.assert_allclose(y,a.S.values,atol=1.e-12)
    fitted=pd.read_csv(OUT/'location_peak.csv').set_index('field')
    primary=pd.read_csv(OUT/'initial_primary.csv')
    rows=[]
    for name,ref,low in [('primary',a.z.values,0.),('separated',a.ref.values,.01)]:
        u=abs(z-ref[i])/(1.+ref[i])
        keep=np.isfinite(ref)
        k=(u>=low)&(u<.05)
        ex=loge[i[k]]
        dr=r[k]
        v=w[k]*(y[i[k]]-y[keep].mean())/keep.sum()
        t=np.log(dr)
        def objective(p):
            q=(t-p[0]+p[1]*ex)/.04
            return -(v@(eval_hermitenorm(3,q)*np.exp(-.5*q*q)))/.04
        x=minimize(objective,[0.,2./3.],method='Nelder-Mead',options={'xatol':1.e-10,'fatol':1.e-13})
        f=fitted.loc[name+'_data']
        assert x.success
        error=x.x-np.array([np.log(f.A),f.gamma])
        np.testing.assert_allclose(error,0.,atol=2.e-6)
        for label,g in [('preprint_1_3',1./3.),('published_2_3',2./3.)]:
            h=primary[(primary.window==name)&(primary.rule==label)].centered.item()
            q=dr/np.exp(-g*ex)
            direct=v@(np.where(q<=1.,1.,-1.)*(abs(q-1.)<.10)*(40.-600.*abs(q-1.)))
            np.testing.assert_allclose(h,direct,atol=1.e-10)
            rows.append(dict(window=name,rule=label,targets=keep.sum(),pairs=k.sum(),H=direct,H_error=direct-h,
                             gamma=x.x[1],A=np.exp(x.x[0]),gamma_error=error[1],log_A_error=error[0],
                             peak=-x.fun,peak_error=-x.fun-f.peak))
    return pd.DataFrame(rows)


if __name__=='__main__':
    a=pd.read_csv(INFO,float_precision='round_trip')
    d=check(a,query(a))
    print(d.to_string(index=False))
    d.to_csv(OUT/'location_verify.csv',index=False,float_format='%.12g')
