"""Geographic deletion of both the target regressions and J2 training sky."""
import numpy as np
import pandas as pd
from .fetch import ROOT,DERIVED
from .sky_fit import fold,FOLDS
from .sky_jack import fit_delete,covariance
from .sky_gram import load
from .mark_analysis import inputs
from .mark_stats import local_residual
from .mark_model import read
from .measure import sky_blocks
from .neighbor_stats import summary


def delete_weights(g,X,Z,blocks,cells):
    W=np.empty((len(cells)+1,len(g)))
    r=local_residual(g,X,Z[:,None])[:,0]
    W[:]=r/(r@r)
    for cell in np.unique(blocks):
        s=np.searchsorted(cells,cell)+1
        keep=blocks!=cell
        r=local_residual(g[keep],X[keep],Z[keep,None])[:,0]
        W[s,~keep]=0.
        W[s,keep]=r/(r@r)
    return W


def combine(W,X,f,beta):
    out=np.zeros(len(W))
    for j in range(FOLDS):
        i=np.flatnonzero(f==j)
        if len(i):
            weighted=W[:,i]@X[i]
            out+=np.einsum('ij,ij->i',weighted,beta[:,j])
    return out


def main():
    a,lens,obs,model=inputs()
    with np.load(DERIVED/'mark_primary.npz') as q:
        k=q['index']
        np.testing.assert_array_equal(q['ids'],a.id.values[k])
        blocks=q['blocks']
        g,Z,X=[q[v] for v in ['s','Z','X']]
        ref=q['weight']
    tiles=load()
    b=sky_blocks(tiles['ra'],tiles['dec'])
    cells=np.union1d(blocks,b)
    beta=fit_delete(tiles,b,cells)
    del tiles
    W=delete_weights(g,X,Z,blocks,cells)
    np.testing.assert_allclose(W[0],ref,atol=1.e-13)
    f=fold(a.ra.values[k])
    V=read(a,design=True)['X'][k]
    y=W@obs.cib4_contrast.values[k]
    pred=combine(W,V,f,beta)
    frozen=W@model['neighbors'][k]
    np.testing.assert_allclose(frozen[0],pred[0],atol=1.e-12,rtol=1.e-12)
    dof=len(np.unique(blocks))-1
    fields={'measured':y,'neighbors':pred,'corrected':y-pred,'frozen':y-frozen,'calibration':frozen-pred}
    rows=[]
    for key,val in fields.items():
        rows.append(dict(quantity=key,n=len(k),n_cells=len(cells),n_target_cells=dof+1,**summary(val,dof)))
    t=pd.DataFrame(rows)
    t.loc[t.quantity=='calibration','p']=np.nan
    t.to_csv(ROOT/'results/mark_calibration.csv',index=False,float_format='%.11g')
    print(t.round(8).to_string(index=False))


if __name__=='__main__':
    main()
