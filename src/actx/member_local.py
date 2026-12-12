"""Local survey-depth checks using simultaneous optical and sky fixed effects."""
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.sparse import csr_matrix
from .mark_stats import PRIMARY,design,sums,observables
from .member_maps import inputs
from .measure import sky_blocks
from .fetch import ROOT


def locality(ra,dec,parts=3,width=6.,offset=0.):
    """Subdivide each geographic error cell in longitude and latitude."""
    lat=(dec+90.-offset)/width
    latidx=np.floor(lat).astype(int)
    mid=(latidx+.5)*width-90+offset
    nlon=np.maximum(1,np.rint(np.cos(np.deg2rad(mid))*360/width)).astype(int)
    lon=((ra-offset)%360)*nlon/360.
    parent=sky_blocks(ra,dec,width,offset)
    i=np.floor((lon%1)*parts).astype(int)
    j=np.floor((lat%1)*parts).astype(int)
    label=(parent*parts+i)*parts+j
    return np.unique(label,return_inverse=True)[1].ravel(),parent


def residual(g,X,area,Y,tol=1.e-10,maximum=250):
    """Alternating orthogonal projections, independently checked against dense least squares."""
    count=np.bincount(area)
    gram=sums(g,X[:,:,None]*X[:,None,:])
    inverse=np.linalg.pinv(gram,rcond=1.e-11,hermitian=True)
    v=Y.copy()
    scale=np.maximum(np.abs(v).max(axis=0),1.e-6)
    for step in range(maximum):
        mean=sums(area,v)/count[:,None]
        v-=mean[area]
        rhs=np.stack([sums(g,x[:,None]*v) for x in X.T],axis=1)
        delta=inverse@rhs
        fitted=np.zeros_like(v)
        for j,x in enumerate(X.T):
            fitted+=x[:,None]*delta[g,j,:]
        v-=fitted
        if np.max(np.abs(fitted).max(axis=0)/scale)<tol:
            if np.max(abs(sums(area,v)/count[:,None])/scale)>tol*2:
                raise ValueError('Incomplete sky demeaning')
            return v,step+1
    raise ValueError('Alternating regression did not converge')


def direct(g,X,area,Y):
    """Eliminate area means, solve for optical terms, then recover the residuals."""
    n,p=X.shape
    i=np.arange(n)
    D=csr_matrix((X.ravel(),(np.repeat(i,p),(g[:,None]*p+np.arange(p)).ravel())),
                 shape=(n,(g.max()+1)*p))
    H=csr_matrix((1./np.sqrt(np.bincount(area)[area]),(area,i)),shape=(area.max()+1,n))
    F=H@D
    G=(D.T@D-F.T@F).toarray()
    rhs=D.T@Y-F.T@(H@Y)
    beta=np.linalg.pinv(G,hermitian=True,rcond=1.e-11)@rhs
    raw=Y-D@beta
    r=raw-H.T@(H@raw)
    if np.max(abs(D.T@r)/np.maximum(np.linalg.norm(Y,axis=0),1.e-8))>1.e-7:
        raise ValueError('Optical projection failed')
    return r


def slope(a,obs,base,tag,parts=3,width=6.,offset=0.,extra=(),mark='logN',interaction=False,both=False):
    k,g,X,Z,pct=design(a,base,score=mark,nuisance=extra)
    area,blocks=locality(a.ra.values[k],a.dec.values[k],parts,width,offset)
    if interaction:
        # Give each part of the sky separate effects in two redshift bands and imaging regimes.
        flag=2*(a.source.values[k]-1)+(a.z.values[k]>.90).astype(int)
        area=np.unique(area*4+flag,return_inverse=True)[1].ravel()
    if both:
        u=Z.copy()
        z=design(a,base,score='bcg')[-2]
        X=np.column_stack([X,z])
        Z=u
    Y=obs.values[k]
    stacked=np.column_stack([Z,Y])
    R=direct(g,X,area,stacked)
    it=0
    if not interaction:
        other,it=residual(g,X,area,stacked)
        np.testing.assert_allclose(R,other,atol=2.e-7)
    z,y=R[:,0],R[:,1:]
    w=z/(z@z)
    beta=w@y
    np.testing.assert_allclose(beta,w@Y,atol=1.e-8)
    np.testing.assert_allclose(w@Z,1.,atol=1.e-8)
    scores=w[:,None]*(y-z[:,None]*beta)
    cells,b=np.unique(blocks,return_inverse=True)
    U=sums(b.ravel(),scores)
    n=len(cells)
    var=(U*U).sum(axis=0)*(n/(n-1))
    out=[]
    q=t.ppf(.975,n-1)
    for j,key in enumerate(obs):
        se=np.sqrt(var[j])
        x=beta[j]
        out.append(dict(variant=tag,score=mark,n=len(k),cells=n,sky_terms=len(np.unique(area)),
                        active=(np.bincount(area)[area]>1).sum(),min_area_width=width/parts,
                        rank_info=z@z,iterations=it,quantity=key,estimate=x,se=se,lo=x-q*se,hi=x+q*se,
                        p=2*t.sf(abs(x/se),n-1) if se>0 else np.nan))
    return pd.DataFrame(out)


def main():
    a,y,lens=inputs()
    ok=lens['baseline_mask']>.99
    obs=observables(a,y,lens)
    keys=PRIMARY+['cib4_a5','cib4_core','tsznull_contrast','polonly_main','baseline_long',
                  'y4_contrast','curl_main','dec','zW1']
    out=[]
    for tag,opts in [('six',dict(parts=1)),('three',dict(parts=2)),('two',{}),
                     ('one',dict(parts=6)),('half',dict(parts=12)),('shifted',dict(offset=3.)),
                     ('interaction',dict(interaction=True)),('width12',dict(width=12.,parts=6)),
                     ('bcg_control',dict(both=True)),('radius_control',dict(extra=('S',))),
                     ('bcg',dict(mark='bcg')),('bcg_given',dict(mark='bcg',extra=('logN','S')))]:
        t0=slope(a,obs[keys],ok,tag,**opts)
        out.append(t0)
        print(tag,t0.iterations.iat[0],t0[['estimate','se']].values[:3].round(7).tolist(),flush=True)
    pd.concat(out,ignore_index=True).to_csv(ROOT/'results/member_local.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    main()
