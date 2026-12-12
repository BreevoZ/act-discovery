"""W3e. Response of the angular pair graph to spectral proximity."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .proximity_pairs import path,INTERVALS,EDGES,SETS
from .edge_estimate import OUT,fields,TERMS,holm,characterize
from .edge_profile import vector,covariance
from .edge_robust import data,KEYS,diff,bootstrap,samples
from .edge_classes import FILTERS,SCALES
from .edge_class_stats import describe

PRIMARY=(0.,.01)


def read(tag):
    with np.load(path(tag)) as f:
        np.testing.assert_equal(f['intervals'],np.asarray(INTERVALS))
        np.testing.assert_equal(f['theta'],EDGES)
        return {k:f[k] for k in f.files}


def project(f,j,filters=FILTERS):
    h=f['cov']@filters
    target=np.broadcast_to(filters,h.shape)
    np.testing.assert_allclose(f['gram']@h,target,atol=2.e-9)
    y=np.einsum('ntba,ntbz->nazt',h,f['score'][:,:,j])
    noise=(h*filters).sum(axis=2)
    var=np.einsum('nta,ntz->nazt',noise,f['noise'][:,:,j])
    return y,var


def profile(Y,V,n,base):
    w=n/n.sum()
    for i,label in enumerate(SCALES):
        a=Y[:,i]
        m,s=vector(a,w)
        if (abs(m).max()>0.) and (np.diag(covariance(s))>0.).all():
            r=characterize(m,s)
        else:
            r=dict(zip(TERMS,m))
        for k,v in enumerate(TERMS):
            r[v+'_baseline']=w@base[:,k]
            r[v+'_assignment']=np.sqrt((w*w)@V[:,i,k])
        yield dict(scale=label,**r)


def ratio_stats(y,n,t,baseline,mask=None):
    if mask is None:
        mask=np.ones(len(n),bool)
    if mask.sum()<10:
        return dict(valid=False,groups=mask.sum()),None
    ix=[SCALES.index(k) for k in KEYS[t]]
    try:
        r,s=diff(y[mask][:,ix],n[mask])
        k,h=diff(baseline[mask],n[mask])
    except ValueError:
        return dict(valid=False,groups=mask.sum()),None
    sign=-1. if t=='desi' else 1.
    r.update(valid=True,directional=student.sf(sign*r['t'],mask.sum()-1),
             earlier=k['gap'],change=r['gap']-k['gap'],change_se=np.sqrt(covariance(s-h)))
    return r,s


def main():
    rows=[]
    contrasts=[]
    checks=[]
    draws=[]
    scores=[]
    for tag in SETS:
        f=read(tag)
        q=fields(tag)
        cover=pd.read_csv(OUT/'pairgraph_coverage.csv')
        cover=cover[cover.survey==tag].set_index('block').loc[f['block']]
        np.testing.assert_equal(f['block'],q['block'])
        np.testing.assert_equal(f['n'],q['n'])
        n=f['n']
        for j,key in enumerate(['main','raw']):
            y,v=project(f,j)
            earlier=data(q,tag,j)
            for z,pair in enumerate(INTERVALS):
                lo,hi=pair
                row=dict(survey=tag,weight=key,low=lo,high=hi)
                Y=y[:,:,z]
                base=f['baseline'][:,:,j,z]
                rows.extend(dict(**row,**rec) for rec in profile(Y,v[:,:,z],n,base))
                r,h=ratio_stats(Y,n,tag,earlier)
                contrasts.append(dict(**row,**r))
                if pair==PRIMARY:
                    if h is not None:
                        ix=[SCALES.index(k) for k in KEYS[tag]]
                        a,leave=bootstrap(Y[:,ix],n,733 if tag=='desi' else 814)
                        draws.append(dict(row,**{'boot_'+k:b for k,b in a.items()}))
                        scores.append(pd.DataFrame(dict(block=f['block'],score=h,leave=leave,
                                                      targets=n,**row)))
                    for label,k in samples(cover):
                        u,_=ratio_stats(Y,n,tag,earlier,k)
                        checks.append(dict(**row,case=label,**u))
    tab=pd.DataFrame(contrasts)
    sel=(tab.weight=='main')&(tab.low==PRIMARY[0])&(tab.high==PRIMARY[1])
    assert sel.sum()==2
    tab.loc[sel,'holm']=holm(tab.loc[sel,'directional'].fillna(1.).values)
    for name,t in dict(moments=pd.DataFrame(rows),contrasts=tab,coverage=pd.DataFrame(checks),
                      bootstrap=pd.DataFrame(draws),scores=pd.concat(scores) if scores else pd.DataFrame()).items():
        t.to_csv(OUT/f'proximity_{name}.csv',index=False,float_format='%.12g')
    print(tab[sel].round(6).to_string(index=False))


if __name__=='__main__':
    main()
