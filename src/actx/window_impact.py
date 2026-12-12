"""Geometric exclusion outliers. Associations and effect of dropping whole neighborhoods."""
import numpy as np
import pandas as pd
from astropy.io import fits
from .catalog import table,r500_arcmin
from .fetch import ROOT,raw,DERIVED
from .geometry import ARCMIN
from .surroundings import wh_table
from .measure import mask_extrema,read_sample,ring_data,annulus
from .robustness import match_catalog
from .bridge_measure import pairs
from .bridge_stats import stats
from .sky_basis import Sources
from .sky_fit import train,fit,FOLDS
from .sky_gram import load,KEYS
from .sky_predict import predict,observations,same


def associations(t):
    a,d,z=(t[k].values for k in ['ra','dec','z'])
    theta=r500_arcmin(z,t.r500.values*1000)
    ok=mask_extrema('mask',a,d,np.full(len(a),7.))[:,0]>.99
    out=t.copy()
    out['usable']=ok
    # Fixed 1.5 arcmin disk relative to a 4.5 to 6 arcmin annulus, no detection cut.
    for key in KEYS:
        value=ring_data(key,a[ok],d[ok],np.full(ok.sum(),3.),maximum=0).real
        out.loc[ok,key]=(annulus(value,0.,.5)-annulus(value,1.5,2.))[:,0]
    for key,cols in [('act',['RADeg','decDeg','redshift','name']),('xray',['RA_XFIT','DEC_XFIT','BEST_Z','NAME'])]:
        with table(key) as q:
            v=[q[col] for col in cols]
            idx,sep=match_catalog(a,d,z,*v[:3],np.minimum(5.,theta),tol=.04)
            out[key]=np.where(idx>=0,v[3][idx],'')
            out[key+'_sep']=np.where(idx>=0,sep,np.nan)
    return out


def subset_impact(p,obs,cases):
    with np.load(DERIVED/'third_fields.npz') as u:
        same(p,u)
        optical=u['associated_spec']
    with np.load(DERIVED/'sky_pred_spec.npz') as u:
        same(p,u)
        pred=u['baseline'][:,:,0]
    tiles=load()
    X=np.load(DERIVED/'sky_design_spec.npy',mmap_mode='r')
    h=fits.getheader(raw(KEYS[0]))
    out=[]
    def measure(variant,predict_y,ok=None,removed=0):
        for name,data in [('observed',obs),('prediction',predict_y),('residual',obs-predict_y),('optical',optical)]:
            t,_=stats(p,data,sel=ok)
            t['filter']=np.where(t.order<=3,'pair','axis')
            t['order']=(t.order-1)%3+1
            out.append(t.assign(field=name,variant=variant,excluded_tiles=removed))
    measure('baseline',pred)
    w=wh_table()
    base=read_sample()
    for tag,flags in [('all_nominal',np.ones(len(cases),bool)),('seam',cases.seam.values)]:
        cut=cases[flags]
        flagged=w[w.id.isin(np.r_[cut.id_i,cut.id_j])]
        src=Sources(flagged,h)
        i,_=src.intersect(p.ra.values,p.dec.values,p.sep.values*ARCMIN)
        ok=np.diff(i)==0
        i,_=src.intersect(tiles['ra'],tiles['dec'],np.deg2rad(np.sqrt(2.)))
        use=np.diff(i)==0
        i,_=src.intersect(base.RA_XFIT.values,base.DEC_XFIT.values,base.theta.values*5*ARCMIN)
        print(tag,'targets within 5 radii plus source support',np.sum(np.diff(i)>0))
        beta=[]
        for f in range(FOLDS):
            take=use&train(tiles['ra'],f)
            beta.append(fit(tiles['gram'][take].sum(axis=0),nmap=1))
        wfit=predict(p,X,np.array(beta))[:,:,0]
        measure(tag,wfit,ok,int((~use).sum()))
    result=pd.concat(out,ignore_index=True)
    sel=(result['filter']=='pair')&(result.order==1)
    print(result[sel][['variant','field','nnear','nfar','excluded_tiles','difference','se']].round(7).to_string(index=False))
    return result


def main():
    cases=pd.read_csv(ROOT/'results/window_cases.csv')
    w=wh_table()
    t=w[w.id.isin(np.r_[cases.id_i,cases.id_j])]
    out=associations(t)
    out.to_csv(ROOT/'results/window_associations.csv',index=False,float_format='%.10g')
    print('Flagged',len(t),'in ACT',out.usable.sum(),'ACT matches',out.act.nunique()-1,'eRASS1',out.xray.nunique()-1,flush=True)
    p=pairs()
    data=subset_impact(p,observations(p,KEYS[0]),cases)
    data.to_csv(ROOT/'results/window_influence.csv',index=False,float_format='%.11g')


if __name__=='__main__':
    main()
