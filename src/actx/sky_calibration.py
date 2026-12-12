"""Can held-out WH24 profiles predict small-scale differences in the pair apertures?"""
import numpy as np
import pandas as pd
from scipy.stats import t
from .sky_gram import load
from .sky_jack import coefficients,fit_delete,covariance
from .sky_predict import observations,NQ
from .sky_fit import KEYS,fold,FOLDS
from .bridge_measure import pairs,atomic
from .bridge_stats import stats
from .measure import sky_blocks
from .ratios import fieller
from .fetch import ROOT,DERIVED


def demean(v,g,w):
    """Residual about each stratum's weighted mean. All-zero strata have zero influence."""
    mass=np.bincount(g,w)
    return v-(np.bincount(g,w*v)/np.where(mass>0,mass,1.))[g]


def slopes(x,y,cell,near,weight):
    """One outcome column, many geographically omitted fits."""
    vals=[]
    for group in [near,~near]:
        s=cell[group]
        z=y[group]
        v=x[:,group]
        w=abs(weight[:,group])
        var=np.empty((len(v),3))
        for b,(j,r) in enumerate(zip(v,w)):
            a=demean(j,s,r)
            t=demean(z,s,r)
            var[b]=[np.sum(r*a*a),np.sum(r*t*t),np.sum(r*a*t)]
        vals.append((var[:,2]/var[:,0],var[:,2]/np.sqrt(var[:,0]*var[:,1]),var))
    return vals


def calibrate(p,tiles,Y,X):
    tab,s=stats(p,Y)
    n=int(tab.blocks.iloc[0])
    tile_bins=sky_blocks(tiles['ra'],tiles['dec'])
    cells=np.union1d(s['block'],tile_bins)
    beta=fit_delete(tiles,tile_bins,cells)
    w=coefficients(s,s['block'],cells)
    keep=s['keep']
    f=fold(p.ra.values[keep])
    y=Y[keep]
    obs=w@y
    rows=[]
    diagnostic=[]
    results=[]
    for j in range(NQ):
        aperture=dict(filter=['pair','axis'][j//3],order=1+j%3)
        x=np.zeros_like(w)
        ref=X[keep,j]
        for k in range(FOLDS):
            select=f==k
            x[:,select]=beta[:,k]@ref[select].T
        pred=np.einsum('ij,ij->i',x,w)
        pair=np.column_stack([pred,obs[:,j]])
        cov=covariance(pair)
        kind,left,right=fieller(*pair[0],cov,n)
        diagnostic.append(dict(**aperture,ratio=pair[0,0]/pair[0,1],set95=kind,left=left,right=right,
                               covariance=cov[0,1],corr=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1])))
        (b0,c0,v0),(b1,c1,v1)=slopes(x,y[:,j],s['cell'],s['near'],w)
        series={'near_slope':(b0,1.),'side_slope':(b1,1.),'difference_slope':(b0-b1,0.),
                'near_corr':(c0,0.),'side_corr':(c1,0.),
                'prediction':(pred,0.),'recalibrated':(obs[:,j]-b1*pred,0.)}
        for name,(data,expected) in series.items():
            se=np.sqrt(covariance(data[:,None])[0,0])
            q=t.ppf(.975,n-1)
            diff=data[1:]-data[1:].mean()
            rows.append(dict(**aperture,quantity=name,value=data[0],se=se,
                             lo=data[0]-q*se,hi=data[0]+q*se,zero_p=2*t.sf(abs(data[0])/se,n-1),
                             reference=expected,p=2*t.sf(abs(data[0]-expected)/se,n-1),
                             minimum=data[1:].min(),maximum=data[1:].max(),
                             largest_contribution=max(diff**2)/(diff@diff)))
        results.append(np.column_stack([v0,v1,pair]))
    return pd.DataFrame(rows),pd.DataFrame(diagnostic),np.stack(results),cells


def main():
    p=pairs()
    X=np.load(DERIVED/'sky_design_spec.npy',mmap_mode='r')
    obs=observations(p,KEYS[0])
    v,ratio,res,cells=calibrate(p,load(),obs,X)
    with np.load(DERIVED/'sky_jack.npz') as z:
        np.testing.assert_allclose(res[:,:,-2].T,z['prediction'],atol=1.e-11)
        np.testing.assert_allclose(res[:,:,-1].T,z['observed'],atol=1.e-11)
        assert np.array_equal(cells,z['cells'])
    atomic(DERIVED/'sky_calibration.npz',values=res,cells=cells)
    v.to_csv(ROOT/'results/sky_calibration.csv',index=False,float_format='%.11g')
    ratio.to_csv(ROOT/'results/sky_ratio.csv',index=False,float_format='%.11g')
    print(v[v['filter']=='pair'][['quantity','order','value','se','p','lo','hi','largest_contribution']].round(6).to_string(index=False))
    print(ratio.round(5).to_string(index=False))


if __name__=='__main__':
    main()
