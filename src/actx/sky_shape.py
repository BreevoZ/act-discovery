"""Adaptive GLS projections of the six moments. These do not estimate a WHIM fraction."""
import numpy as np
import pandas as pd
from scipy.stats import chi2,t
from scipy.interpolate import CubicSpline
from .bridge_measure import pairs
from .bridge_stats import stats,group_sum
from .sky_predict import observations,same
from .sky_jack import covariance
from .sky_calibration import demean
from .bridge_mock import tube,blob,SIGMA,plane_nodes,flat
from .fetch import ROOT,DERIVED
from .kernel_norm import positive_area

WIDTHS=[.1,.2]


def leverage(p,s):
    """Diagnostics with fixed calibration and stratum weights. Downweight by prediction only."""
    with np.load(DERIVED/'sky_pred_spec.npz') as z:
        same(p,z)
        X=z['baseline'][s['keep'],:,0]
    Y=observations(p,'cib4')[s['keep']]
    out=[]
    for j,(xx,yy) in enumerate(zip(X.T,Y.T)):
        limits=[('all',np.inf)]
        limits+=[(f'clip{c}',v) for c,v in zip([95,99,99.9],np.percentile(abs(xx),[95.,99.,99.9]))]
        limits+=[(f'drop{c}',v) for c,v in zip([95,99,99.9],np.percentile(abs(xx),[95.,99.,99.9]))]
        for name,limit in limits:
            keep=np.ones(len(xx))
            if name.startswith('drop'):
                keep=abs(xx)<=limit
            elif name.startswith('clip'):
                keep=(limit/np.maximum(limit,abs(xx)))**2
            for group,g in [('near',s['near']),('side',~s['near'])]:
                w=s['weight'][g]*keep[g]
                a=demean(xx[g],s['cell'][g],w)
                b=demean(yy[g],s['cell'][g],w)
                den=w@(a*a)
                slope=(w*a)@b/den
                u=group_sum(w*a*(b-slope*a)/den,s['block'][g])
                influence=group_sum(w*a*a/den,s['block'][g])
                out.append(dict(filter=['pair','axis'][j//3],order=j%3+1,group=group,
                                variant=name,limit=limit,affected=(keep[g]<1).sum(),
                                slope=slope,fixed_se=np.linalg.norm(u)*np.sqrt(len(u)/(len(u)-1)),
                                max_variance=np.max(u*u)/(u@u),
                                max_weight=influence.max()))
    return pd.DataFrame(out)


def transmission(separation,w,width,nr=110,na=320,npts=41):
    """Mean template response for fixed intrinsic peak across actual near geometries."""
    x,y,area=plane_nodes(nr,na)
    weights=[]
    for axis in [False,True]:
        for order in [1,2,3]:
            k=flat(x,y,.5,order,axis=axis)
            weights.append((area*k/positive_area(.5,order,axis)).ravel())
    kernels=np.stack(weights)
    nodes=np.geomspace(8.,50.,npts)
    def calc(d):
        images=[f(2*x,2*y,2*width,2*SIGMA/d).ravel() for f in [tube,blob]]
        return np.stack(images)@kernels.T
    values=CubicSpline(nodes,[calc(d) for d in nodes])(separation)
    return np.einsum('n,nkj->kj',w,values)


def gls(y,cov,templates):
    """Positive definite covariance, with signed template amplitudes."""
    names=list(templates)
    Q=np.linalg.inv(cov)
    X=np.column_stack(list(templates.values())) if names else np.zeros((len(y),0))
    G=np.linalg.inv(X.T@Q@X)
    A=G@X.T@Q
    beta=A@y
    delta=y-X@beta
    chi=delta@Q@delta
    dof=len(y)-len(beta)
    return names,beta,np.sqrt(G.diagonal()),chi,dof,A


def projected(s,p,ng):
    ind=s['near']
    sep=p.sep.values[s['keep']][ind]
    w=s['weight'][ind]
    d=pd.read_csv(ROOT/'results/endpoint_response.csv')
    nuisance={k:d[d.variant==k].near.values for k in ['d_shift','d_shear']}
    with np.load(DERIVED/'sky_jack.npz') as z:
        samples={k:z[k] for k in ['observed','residual']}
    with np.load(DERIVED/'sky_calibration.npz') as z:
        v=z['values']
        samples['recalibrated']=(v[:,:,-1]-v[:,:,-2]*v[:,:,5]/v[:,:,3]).T
    rows=[]
    matrices=[]
    for width in WIDTHS:
        responses=transmission(sep,w,width)
        check=transmission(sep,w,width,156,512,61)
        np.testing.assert_allclose(check,responses,atol=3.e-7)
        signatures=dict(**nuisance,tube=responses[0],blob=responses[1])
        for key,x in signatures.items():
            matrices.extend(dict(width=width,shape=key,filter=['pair','axis'][j//3],order=j%3+1,response=u)
                            for j,u in enumerate(x))
        for field,draws in samples.items():
            cov=covariance(draws)
            y=draws[0]
            for option in ['zero','offset','shear','deformation','tube','tube_deformation','tube_blob_deformation','blob_deformation']:
                basis={}
                if 'tube' in option:
                    basis['tube']=signatures['tube']
                if 'blob' in option:
                    basis['blob']=signatures['blob']
                if option in ['offset','shear']:
                    k='d_shift' if option=='offset' else 'd_shear'
                    basis[k]=nuisance[k]
                if 'deformation' in option:
                    basis.update(nuisance)
                names,v,se,q,dof,A=gls(y,cov,basis)
                row=dict(field=field,model=option,width=width,chi2=q,dof=dof,reference_p=chi2.sf(q,dof))
                for j,name in enumerate(names):
                    row[name]=v[j]
                    row[name+'_se']=se[j]
                    if name=='tube':
                        row['left']=v[j]-t.ppf(.975,ng-1)*se[j]
                        row['right']=v[j]+t.ppf(.975,ng-1)*se[j]
                        for k,a in enumerate(A[j]):
                            row[f'weight_{k+1}']=a
                rows.append(row)
    return pd.DataFrame(rows),pd.DataFrame(matrices)


def main():
    p=pairs()
    t,s=stats(p,observations(p,'cib4'))
    a=leverage(p,s)
    a.to_csv(ROOT/'results/sky_leverage.csv',index=False,float_format='%.10g')
    tab,mat=projected(s,p,t.blocks.iloc[0])
    tab.to_csv(ROOT/'results/sky_shape.csv',index=False,float_format='%.10g')
    mat.to_csv(ROOT/'results/sky_signatures.csv',index=False,float_format='%.10g')
    print(a[(a['filter']=='pair')&(a.order==1)][['group','variant','limit','slope','fixed_se','max_variance']].round(4).to_string(index=False))
    cols=['width','model','tube','tube_se','d_shift','d_shear','blob','chi2','dof','reference_p']
    print(tab[tab.field=='residual'][cols].round(5).to_string(index=False))


if __name__=='__main__':
    main()
