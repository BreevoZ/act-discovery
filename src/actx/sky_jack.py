"""Re-fit training and pair-stratum totals after geographic cell deletion."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .bridge_measure import pairs,atomic
from .bridge_stats import stats,holm
from .measure import sky_blocks
from .sky_gram import load
from .sky_predict import observations,same,NQ
from .sky_fit import fold,train,fit,FOLDS,NCOL,KEYS
from .fetch import DERIVED,ROOT


def fit_delete(tiles,blocks,cells):
    """First row retains the full training sky. All others omit one sky cell."""
    G=tiles['gram']
    result=np.empty((len(cells)+1,FOLDS,NCOL))
    for f in range(FOLDS):
        use=train(tiles['ra'],f)
        total=G[use].sum(axis=0)
        result[:,f]=fit(total,nmap=1)[:,0]
        for i in np.unique(blocks[use]):
            k=np.searchsorted(cells,i)
            sub=total-G[use&(blocks==i)].sum(axis=0)
            result[k+1,f]=fit(sub,nmap=1)[:,0]
    return result


def coefficients(s,blocks,cells):
    """Signed weights conditional on keeping all but one geographic block."""
    x=s['cell']
    w=s['w']
    near=s['near']
    n=len(cells)+1
    lost=1+np.searchsorted(cells,blocks)
    assert np.array_equal(cells[lost-1],blocks)
    hist=np.zeros((n,x.max()+1,2))
    np.add.at(hist,(lost,x,(~near).astype(int)),w)
    both=hist.sum(axis=0)-hist
    a,b=both[:,:,0],both[:,:,1]
    den=np.where(a+b>0,a+b,1.)
    d=(a*b/den).sum(axis=1)
    gain=np.stack([b/den,-a/den],axis=2)/d[:,None,None]
    # Memory bounded by one double for each (block, pair).
    result=np.empty((n,len(w)))
    for j in range(0,len(w),4096):
        sl=slice(j,j+4096)
        result[:,sl]=gain[:,x[sl],(~near[sl]).astype(int)]*w[sl]
    result[lost,np.arange(len(w))]=0.
    np.testing.assert_allclose(result[:,near].sum(axis=1),1.,atol=1.e-11)
    np.testing.assert_allclose(result[:,~near].sum(axis=1),-1.,atol=1.e-11)
    np.testing.assert_allclose(abs(result[0]),s['weight'],atol=1.e-11)
    return result


def compress(X,folds,weight):
    """Sufficient statistics per delete-one, aperture family, order, test fold and column."""
    assert X.shape==(len(folds),NQ,NCOL)
    result=np.zeros((len(weight),NQ,FOLDS,NCOL))
    for f in range(FOLDS):
        ids=np.flatnonzero(folds==f)
        if len(ids):
            result[:,:,f,:]=(weight[:,ids]@X[ids].reshape(len(ids),-1)).reshape(len(weight),NQ,NCOL)
    return result


def covariance(values):
    """Delete-one cluster jackknife, first row is the full sample."""
    b=values[1:]-values[1:].mean(axis=0)
    return b.T@b*((len(b)-1)/len(b))


def evaluate(p,tiles,obs,X,pred,width,offset=0.,tag='baseline',**kwargs):
    base,s=stats(p,obs,width=width,offset=offset,**kwargs)
    keep=s['keep']
    b=p[keep]
    tile_cell=sky_blocks(tiles['ra'],tiles['dec'],width,offset)
    cells=np.union1d(s['block'],tile_cell)
    beta=fit_delete(tiles,tile_cell,cells)
    coef=coefficients(s,s['block'],cells)
    f=fold(b.ra.values)
    U=compress(X[keep],f,coef)
    v=coef@obs[keep]
    model=np.einsum('bqfj,bfj->bq',U,beta)
    fixed=coef@pred[keep]
    np.testing.assert_allclose(v[0],base.difference,atol=2.e-12)
    np.testing.assert_allclose(model[0],fixed[0],atol=2.e-12)
    results={'observed':v,'prediction':model,'residual':v-model,
             'prediction_fixed':fixed,'residual_fixed':v-fixed,'refit_only':model-fixed}
    rows=[]
    dof=int(base.blocks.iloc[0])-1
    for kind,data in results.items():
        cov=covariance(data)
        for j in range(data.shape[1]):
            x=data[0,j]
            se=np.sqrt(cov[j,j])
            l=data[1:,j]
            sig=2*t.sf(abs(x/se),dof) if kind!='refit_only' else np.nan
            rows.append(dict(variant=tag,width=width,offset=offset,kind=kind,filter=['pair','axis'][j//3],
                             order=1+j%3,estimate=x,se=se,p=sig,
                             lo=x-t.ppf(.975,dof)*se,hi=x+t.ppf(.975,dof)*se,
                             blocks=len(cells),pair_blocks=dof+1,leave_min=l.min(),leave_max=l.max(),
                             max_fraction=((l-l.mean())**2).max()/((l-l.mean())**2).sum()))
    t1=pd.DataFrame(rows)
    sel=(t1['filter']=='pair')&(t1.kind=='residual')&(t1.order!=2)
    t1.loc[sel,'holm_2']=holm(t1.p.values[sel])
    if tag=='baseline':
        atomic(DERIVED/'sky_jack.npz',**results,cells=cells)
    return t1


def main():
    tiles=load()
    p=pairs()
    obs=observations(p,KEYS[0])
    X=np.load(DERIVED/'sky_design_spec.npy',mmap_mode='r')
    with np.load(DERIVED/'sky_pred_spec.npz') as z:
        same(p,z)
        pred=z['baseline'][:,:,0]
    output=[]
    for tag,width,offset in [('baseline',6.,0.),('shifted',6.,3.),('wide',12.,0.)]:
        df=evaluate(p,tiles,obs,X,pred,width,offset,tag)
        output.append(df)
        print(tag,flush=True)
        valid=df.kind.isin(['observed','residual','prediction','refit_only'])&(df['filter']=='pair')
        print(df[valid][['kind','order','estimate','se','p','holm_2','lo','hi','max_fraction']].round(8).to_string(index=False),flush=True)
    pd.concat(output,ignore_index=True).to_csv(ROOT/'results/sky_jack.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    main()
