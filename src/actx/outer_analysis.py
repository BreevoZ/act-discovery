"""L3. Pressure contrast beyond both cluster apertures, including far control."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .bridge_measure import pairs,load as measured
from .bridge_stats import stats,balance
from .fetch import ROOT,DERIVED
from .measure import sky_blocks
from .outer_measure import FILTERS,load
from .outer_pairs import FAR
from .sky_gram import load as get_tiles,KEYS
from .sky_fit import fold
from .sky_predict import predict,footprint
from .sky_jack import coefficients,fit_delete,covariance,compress


def verify(p,data,X):
    old=pairs()
    inside=abs(p.dv.values)<12000.
    k=pd.MultiIndex.from_frame(old[['ida','idb']]).get_indexer(pd.MultiIndex.from_frame(p[inside][['ida','idb']]))
    if not np.all(k>=0):
        raise ValueError('Original identifiers missing')
    for j,key in enumerate(KEYS):
        v=measured(old,key)[k,0,0]
        np.testing.assert_allclose(data[inside,0,j],v,rtol=1.e-11,atol=3.e-11)
    original=np.load(DERIVED/'sky_design_spec.npy',mmap_mode='r')
    np.testing.assert_allclose(X[inside,0],original[k,0],rtol=1.e-11,atol=1.e-11)
    print('Matched original values, profiles',len(k),'minimum RA margin',footprint(p).min(),flush=True)


def safe_weights(p,s):
    """Extra balance variables for a wider redshift interval."""
    actual=p.copy()
    actual['z_low']=np.minimum(actual.za,actual.zb)
    actual['z_high']=np.maximum(actual.za,actual.zb)
    d=balance(actual,s)
    for name in ['za','zb','z_low','z_high']:
        v=actual[name].values[s['keep']]
        a=s['near']
        w=s['weight']
        l=v[a]; r=v[~a]
        x=w[a]@l
        y=w[~a]@r
        d.loc[len(d)]=[name,l.mean(),r.mean(),x,y,(x-y)/np.sqrt(.5*(l.var()+r.var()))]
    return d


def primary(p,obs,X,pred,tag,cells,beta,**opts):
    result,s=stats(p,obs-pred,eta=(3.,6.),**opts)
    keep=s['keep']
    f=fold(p.ra.values[keep])
    dof=result.blocks.iat[0]-1
    w=coefficients(s,s['block'],cells)
    projection=compress(X[keep],f,w)
    fit=np.einsum('bqfj,bfj->bq',projection,beta)
    direct=w@obs[keep]
    fixed=w@pred[keep]
    np.testing.assert_allclose(fit[0],fixed[0],atol=1.e-11)
    np.testing.assert_allclose(direct[0]-fit[0],result.difference,atol=1.e-11)
    out=[]
    for name,value in [('observed',direct),('prediction',fit),('residual',direct-fit),('fixed',direct-fixed)]:
        se=np.sqrt(covariance(value).diagonal())
        for j,key in enumerate(FILTERS):
            v=value[0,j]
            tcrit=t.ppf(.975,dof)
            out.append(dict(contrast=tag,field=name,kernel=key,nnear=s['near'].sum(),nfar=(~s['near']).sum(),
                            estimate=v,se=se[j],blocks=dof+1,lo=v-tcrit*se[j],hi=v+tcrit*se[j],
                            p=2*t.sf(abs(v/se[j]),dof),
                            leave_min=value[1:,j].min(),leave_max=value[1:,j].max()))
    return pd.DataFrame(out),safe_weights(p,s).assign(contrast=tag)


def main():
    p=pairs('outer')
    data,X,ends=load(p)
    verify(p,data,X)
    with np.load(DERIVED/'sky_fit.npz') as f:
        pred=predict(p,X,f['baseline'])
    tiles=get_tiles()
    blocks=sky_blocks(tiles['ra'],tiles['dec'])
    cells=np.union1d(blocks,p.block)
    beta=fit_delete(tiles,blocks,cells)
    del tiles
    jack=[]
    balance_tab=[]
    checks=[]
    def check(field,v,name='nominal',transformed=False,**kw):
        if transformed:
            pp=p.assign(eta=(p.eta-2.).clip(1,4))
            eta=(1.,4.)
        else:
            pp=p
            eta=(3.,6.)
        d,_=stats(pp,v,eta=eta,**kw)
        checks.append(d.assign(field=field,contrast=tag,kernel=FILTERS,variant=name))
    for tag,opts in [('near_side',{}),('near_far',dict(side=FAR)),
                     ('side_far',dict(lower=6000.,upper=12000.,side=FAR))]:
        d,a=primary(p,data[:,:,0],X,pred[:,:,0],tag,cells,beta,**opts)
        jack.append(d)
        balance_tab.append(a)
        print(d[(d.kernel=='primary')].round(7).to_string(index=False),flush=True)
        for j,k in enumerate(KEYS):
            check(k,data[:,:,j],**opts)
            check(k+'_model',pred[:,:,j],**opts)
            check(k+'_residual',data[:,:,j]-pred[:,:,j],**opts)
        check('endpoints',ends,**opts)
        check('bridge_transfer',data[:,:,3],**opts)
        difference=data[:,:,0]-pred[:,:,0]
        for name,kk in [('equal',dict(equal=True)),('dense',dict(method='dense')),
                        ('stratify_eta',dict(transformed=True)),('block12',dict(width=12.)),
                        ('eta_3_4',dict(sel=p.eta<4.)),('eta_4_6',dict(sel=p.eta>=4.)),
                        ('low_z',dict(sel=p.z<.35)),('high_z',dict(sel=p.z>=.35)),
                        ('sep24',dict(sel=p.sep<24.))]:
            check('cib4_residual',difference,name,**opts,**kk)
    for name,rows in [('jack',jack),('balance',balance_tab),('checks',checks)]:
        pd.concat(rows,ignore_index=True).to_csv(ROOT/f'results/outer_{name}.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    main()
