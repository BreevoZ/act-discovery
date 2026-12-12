"""Cross-fitted pressure per WH24 proxy using angular sky wedges."""
import numpy as np
import pandas as pd
from scipy.linalg import solve_triangular
from scipy.optimize import nnls
from .sky_gram import load,KEYS,TILE
from .sky_basis import NCOL,SHAPE,WIDTH,MCUT,ZCUT
from .bridge_measure import atomic
from .fetch import ROOT,DERIVED

FOLDS=6
BUFFER=6.
MODELS=['baseline','signed','tied','narrow']
RIDGE=1.e-8


def fold(ra):
    return np.floor((ra%360)*FOLDS/360).astype(int)


def difference(ra,region):
    return abs((ra-(region+.5)*360/FOLDS+180.)%360-180.)


def train(ra,region):
    return difference(ra,region)>180/FOLDS+BUFFER


def transform(kind):
    if kind=='tied':
        return np.tile(np.eye(NCOL//2),(2,1))
    if kind=='narrow':
        return np.eye(NCOL)[:,np.arange(NCOL)%len(WIDTH)!=len(WIDTH)-1]
    if kind in ['baseline','signed']:
        return np.eye(NCOL)
    raise ValueError(kind)


def fit(g,kind='baseline',nmap=3):
    """Fit the normalized normal equations with an optional nonnegativity constraint."""
    t=transform(kind)
    a=t.T@g[:NCOL,:NCOL]@t
    b=t.T@g[:NCOL,NCOL:NCOL+nmap]
    scale=np.sqrt(np.diag(a))
    if not np.all(scale>0):
        raise ValueError('Empty column')
    c=a/scale[:,None]/scale[None,:]
    L=np.linalg.cholesky(c+RIDGE*np.eye(len(c)))
    right=solve_triangular(L,b/scale[:,None],lower=True)
    beta=solve_triangular(L.T,right)
    if kind!='signed':
        for j in range(min(2,nmap)):
            beta[:,j]=nnls(L.T,right[:,j],maxiter=len(c)*8)[0]
    return t@(beta/scale[:,None])


def describe(g,beta,j):
    b=beta[:,j]
    xx=b@g[:NCOL,:NCOL]@b
    yy=g[NCOL+j,NCOL+j]
    xy=b@g[:NCOL,NCOL+j]
    return dict(r2=(2*xy-xx)/yy,rho=xy/np.sqrt(xx*yy),
                slope=xy/xx,nonzero=(abs(b)>1.e-12).sum())


def columns():
    spec,z,m,k=np.unravel_index(np.arange(NCOL),SHAPE)
    return pd.DataFrame(dict(column=np.arange(NCOL),spec=spec,z_bin=z,m_bin=m,
                             z_lo=np.array([0]+ZCUT)[z],mass_lo=np.array([0]+MCUT)[m],
                             width=WIDTH[k]))


def solve(tiles):
    ra=tiles['ra']
    test=fold(ra)
    G=tiles['gram']
    profiles=[]
    validation=[]
    pred={kind:np.zeros((FOLDS,NCOL,len(KEYS))) for kind in MODELS}
    for f in range(FOLDS):
        take=train(ra,f)
        assert not np.any(take&(test==f))
        g=G[take].sum(axis=0)
        h=G[test==f].sum(axis=0)
        for kind in MODELS:
            beta=fit(g,kind)
            pred[kind][f]=beta
            profiles.append(columns().assign(fold=f,model=kind,**dict(zip(KEYS,beta.T))))
            for j,key in enumerate(KEYS):
                for phase,u,i in [('train',g,take),('test',h,test==f)]:
                    validation.append(dict(fold=f,model=kind,phase=phase,key=key,
                                           tiles=i.sum(),pixels=tiles['pixels'][i].sum(),
                                           area_deg2=tiles['area'][i].sum()/120**2,
                                           **describe(u,beta,j)))
    return pred,pd.concat(profiles,ignore_index=True),pd.DataFrame(validation)


def main():
    tiles=load()
    out,beta,valid=solve(tiles)
    beta.to_csv(ROOT/'results/sky_columns.csv',index=False,float_format='%.10g')
    valid.to_csv(ROOT/'results/sky_validation.csv',index=False,float_format='%.10g')
    atomic(DERIVED/'sky_fit.npz',**out)
    sel=valid[(valid.model=='baseline')&(valid.phase=='test')]
    print(sel[['fold','key','tiles','area_deg2','rho','slope','r2','nonzero']].round(5).to_string(index=False))
    print(len(tiles['ra']),'tiles',tiles['pixels'].sum(),'pixels',tiles['area'].sum()/120**2,'deg2')


if __name__=='__main__':
    main()
