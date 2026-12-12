"""V2c. Can common slopes explain z-balanced and reciprocal rankings together?"""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from .balance import build,joint
from .balance_analysis import CENTRAL,COHORTS,ORDER,OUT
from .matched_maps import load
from .matched_literal import direct_pairs
from .matched_analysis import frame,basic,holm
from .matched_rank import groups,add

FIELDS=CENTRAL+['cib_core','cib2_core','y4_core','delta_y4_core','tsznull_core',
                 'cib4_mid','cib4_long_beam','cib4_small_beam','baseline_main',
                 'baseline_small_beam','polonly_long_beam','tonly_long_beam',
                 'curl_long_beam','diff_f150_f090_long_beam','logR','zmag','w1mag']


def reconcile(M,S):
    """Four columns are reciprocal rankings, followed by the z-only ones.

    The first two rows are the optical predictors, remaining rows are responses.
    Linearize the residual, including slopes and both sets of optical contrasts.
    """
    x,y=M[:2],M[2:]
    i,j=S[:,:2],S[:,2:]
    W=np.linalg.inv(x[:,:2])
    slope=y[:,:2]@W
    e=y-slope@x
    u=j-slope@i
    ds=u[:,:,:2]@W
    return slope,ds,e[:,2:],u[:,:,2:]-ds@x[:,2:]


def summary(row,r,s):
    n=len(s)
    cov=s.T@s*n/(n-1)
    se=np.sqrt(np.diag(cov))
    corr=cov[0,1]/(se[0]*se[1])
    if abs(corr)>=1.-1.e-9:
        raise ArithmeticError('Singular residual covariance')
    Q=r@np.linalg.solve(cov,r)
    return dict(**row,blocks=n,B_residual=r[0],B_se=se[0],M_residual=r[1],M_se=se[1],
                correlation=corr,statistic=Q,p=chi2.sf(Q,2))


def regress(a,v,y,cells,blocks):
    """Fit nuisance columns within the exact strata using the selected optical sample."""
    b,g=groups(a)
    count=np.bincount(g)
    def center(t):
        return t-add(g,t,len(count))[g]/count[g,None]
    x=center(v)
    h=center(y)
    inv=np.linalg.inv(x.T@x)
    beta=inv@(x.T@h)
    u=inv@x.T
    err=h-x@beta
    E=np.empty((len(blocks),x.shape[1],h.shape[1]))
    assert (b==cells).all()
    supported=np.isin(b,blocks)
    idx=np.searchsorted(blocks,b[supported])
    # Absent cells can have only no variation in either of the two optically ranked columns.
    # Use the union with the OLS cells to keep any higher-order nuisance information.
    assert supported.all()
    for k in range(h.shape[1]):
        E[:,:,k]=add(idx,u.T*err[:,k,None],len(blocks))
    return beta,E


def features(a):
    b=a.bcg.values-11.4
    m=a.logM.values+.1
    N=np.log10(a.Ngal.values/8.)
    z=a.z.values-.85
    flag=a.source.values-1.
    return dict(B=b,m=m,z=a.z.values,B2=b*b,m2=m*m,Bm=b*m,BN=b*N,mN=m*N,
                Bz=b*z,mz=m*z,Bi=b*flag,mi=m*flag,B3=b**3,m3=m**3,
                B2m=b*b*m,m2B=b*m*m,m2N=m*m*N,B2N=b*b*N,N2m=N*N*m,N2B=N*N*b,
                R=a.logR.values)


def study(name,a,y,maps=FIELDS):
    f=features(a)
    h=pd.DataFrame(f)
    v=pd.concat([y[maps],h],axis=1)
    fits=[]
    raw=[]
    for key in ORDER:
        pos=direct_pairs(a.assign(mass=a[key].values))
        fits.append(build(a,key,positions=pos).evaluate(v))
        raw.append(build(a,key,'z',positions=pos).evaluate(v))
    cols=['B','m']+maps
    M,S,blocks=joint(fits+raw,cols)
    slope,sbeta,r,s=reconcile(M,S)
    se=np.sqrt((sbeta**2).sum(axis=0)*len(S)/(len(S)-1))
    results=[]
    for k,label in enumerate(maps):
        meta=dict(cohort=name,field=label,model='affine',slope_B=slope[k,0],slope_B_se=se[k,0],
                  slope_M=slope[k,1],slope_M_se=se[k,1],obs_B=M[k+2,2],obs_M=M[k+2,3],
                  pred_B=M[k+2,2]-r[k,0],pred_M=M[k+2,3]-r[k,1])
        results.append(summary(meta,r[k],s[:,k]))
    # Secondary diagnostics. Add only higher-order terms to the same closure.
    # First residualize their contribution via OLS with free main slopes.
    cells,_=groups(a)
    all_blocks=np.unique(cells)
    j=np.searchsorted(all_blocks,blocks)
    for model,dim in [('quadratic',6),('varying',12),('cubic',20),('radius',21)]:
        X=list(f)[:dim]
        checks=[k for k in maps if k in [*CENTRAL,'y4_core','tsznull_core','polonly_long_beam']]
        b,ds=regress(a,h[X].values,y[checks].values,cells,all_blocks)
        o,u,_=joint(fits+raw,X[2:])
        pred=o.T@b[2:]
        for k,label in enumerate(checks):
            m=maps.index(label)
            F=M[[0,1,2+m]].copy()
            F[2]-=pred[:,k]
            R=np.zeros((len(all_blocks),3,4))
            R[j]=S[:,[0,1,2+m]]
            R[j,2]-=(u.transpose(0,2,1)@b[2:,k])
            R[:,2]-=ds[:,2:,k]@o
            p,db,residual,score=reconcile(F,R)
            meta=dict(cohort=name,field=label,model=model,obs_B=M[2+m,2],obs_M=M[2+m,3],
                      pred_B=M[2+m,2]-residual[0,0],pred_M=M[2+m,3]-residual[0,1])
            results.append(summary(meta,residual[0],score[:,0]))
    return results


def main():
    rows=[]
    for name in COHORTS:
        a,g=load(name)
        k=basic(a)
        sub=a[k].reset_index(drop=True)
        y=frame(a,g)[k].reset_index(drop=True)
        rows+=study(name,sub,y)
        print(name,len(rows),flush=True)
    q=pd.DataFrame(rows)
    keep=q.field.isin(CENTRAL)&(q.model=='affine')
    q.loc[keep,'holm_8']=holm(q.loc[keep,'p'].values)
    print(q.loc[keep,['cohort','field','B_residual','B_se','M_residual','M_se','statistic','holm_8']].round(7).to_string(index=False))
    q.to_csv(OUT/'optical_closure.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
