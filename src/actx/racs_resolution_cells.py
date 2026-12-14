"""Z99c. Coarsened balance and paired spectral subgroup contrasts."""
import numpy as np
import pandas as pd
from scipy import linalg
from scipy.stats import t
from . import racs_resolution_balance as b
from .compact import ROOT,write_csv

CASES=['main','fine','coarse','shift','location','change','shape','compact','first',
       'old','old_joint','bright','faint','ow_joint','ow_first','ow_old','ow_old_joint']
EDGES=[-1.2,-.9,-.7,-.5,-.2]
BANDS=['all','steep','flat']
TERMS=['site','site_on','site_off','match20','reject']
GAPS=['flux_index','color','wide','p_wide','p_noise','abs_change','change','beam','code',
      'compact','sep','dec','nv_sep','axis']


def data(w,case):
    if case not in CASES:
        raise ValueError('case')
    k=case.removeprefix('ow_')
    u=b.restrict(w,k) if k in b.MODELS else w
    if k=='first':
        return u,u.flux.values,u.A1.values
    if k=='old':
        return u,u.s_flux.values,u.B.values
    return u,u.F.values,u.A.values


def labels(a,f,c,case):
    df,dc={'fine':(.10,.05),'coarse':(.40,.20)}.get(case,(.20,.10))
    delta=.5 if case=='shift' else 0.
    features=[a.code.values,np.floor(np.log(f/20.)/df+delta),
              np.floor((c+.5)/dc+delta),c>=-.5]
    extra=dict(location=[np.floor(a.ra.values/36.),np.floor((a.dec.values+40.)/5.)],
                shape=[np.floor((a.wide.values-1.)/.04)],
                change=[np.searchsorted([-.08,-.03,.03,.08],a.D.values)],
                compact=[a.n_compact.values,np.minimum(np.floor(a.sep.values/1.5),2)])
    return np.unique(np.column_stack(features+extra.get(case,[])),axis=0,return_inverse=True)[1]


def coarsened(code,z):
    """Each shared stratum has total comparison weight proportional to n0*n1/n."""
    n1=np.bincount(code,z)
    n=np.bincount(code)
    p=np.divide(n1,n,out=np.zeros_like(n1),where=n>0)
    mass=(n1*(1.-p)).sum()
    if not mass>0.:
        raise ArithmeticError('no shared cells')
    return (z-p[code])/mass,mass,int(((n1>0)&(n1<n)).sum())


def independent(x):
    """Remove only constant or exactly redundant subgroup columns, keeping the intercept."""
    y=x[:,1:]-x[:,1:].mean(axis=0)
    _,r,perm=linalg.qr(y,pivoting=True,mode='economic')
    n=np.sum(np.abs(r.diagonal())>1.e-10)
    reduced=np.c_[x[:,0],y[:,perm[:n]]]
    scale=reduced[:,1:].std(axis=0)
    reduced[:,1:]/=scale
    np.testing.assert_allclose(reduced@np.linalg.lstsq(reduced,x,rcond=None)[0],x,atol=1.e-8)
    return reduced


def rows(a,flux,c):
    d=a.D.values
    y=a[TERMS].values*100.
    features=np.column_stack([np.log(flux),c,a.wide,a.p_wide,a.p_noise,abs(d),d,
                   a.p_beam1,a.code,a.n_compact,a.sep,a.dec,a.n_sep,a.norm_axis])
    if not np.isfinite(features).all():
        raise ValueError('missing predictor')
    return y,features


def prepare(out,case,band,a,sel,cells,x,y,features):
    z=a.resolved.values[sel]
    meta=dict(case=case,band=band,n=len(z))
    q=cells[sel]
    cols=0
    if x is None:
        w,mass,groups=coarsened(q,z)
        np.testing.assert_allclose(np.bincount(q,w),0.,atol=1.e-9)
        def fit(keep):
            return coarsened(q[keep],z[keep])[0]
    else:
        h=independent(x[sel])
        cols=h.shape[1]
        beta,w,_,_,mass=b.overlap(h,z)
        mass/=2.
        groups=-1
        def fit(keep):
            return b.overlap(h[keep],z[keep],beta)[1]
    v=y[sel]
    obj=features[sel]
    support=[]
    score=[]
    for flag in [0,1]:
        mask=z==flag
        wj=w[mask]*(2*flag-1)
        np.testing.assert_allclose(wj.sum(),1.,atol=1.e-9)
        assert wj.min()>=0.
        score.append(wj@v[mask])
        support.append(dict(**meta,flag=flag,terms=cols,mixed=groups,number=mask.sum(),
                used=(wj>0.).sum(),mass=mass,effective=1./(wj@wj),maximum=wj.max(),
                on_count=np.round(v[mask,1].sum()/100.),raw=v[mask,0].mean(),
                **dict(zip(TERMS,score[-1],strict=True)),
                **dict(zip(GAPS,wj@obj[mask],strict=True))))
    np.testing.assert_allclose(w@v,score[1]-score[0],atol=1.e-9)
    out['support'].extend(support)
    def run(keep):
        used=keep[sel]
        return fit(used)@v[used]
    return w@v,run


def band_masks(c,case):
    masks={'all':np.ones(len(c),bool),'steep':c<-.5,'flat':c>=-.5}
    if case=='main':
        group=np.searchsorted(EDGES,c,side='right')
        masks.update({'band'+str(j):group==j for j in range(6)})
    if case.startswith('ow_'):
        del masks['all']
    return masks


def evaluate(case,a,flux,c):
    out={k:[] for k in ['main','grid','support','delete']}
    y,features=rows(a,flux,c)
    cells=labels(a,flux,c,case)
    x=b.design(a,case[3:])[0] if case.startswith('ow_') else None
    masks=band_masks(c,case)
    names=[*masks,'flat_minus_steep']
    estimators={k:prepare(out,case,k,a,sel,cells,x,y,features) for k,sel in masks.items()}
    cache={}
    v0={k:u[0] for k,u in estimators.items()}
    def array(v):
        return np.vstack([*v.values(),v['flat']-v['steep']])
    point=array(v0)
    for width,phase in b.b.s.GRID:
        region=b.b.s.s.region(a.ra.values,width,phase)
        ids=np.unique(region)
        runs=[]
        for reg in ids:
            keep=region!=reg
            token=keep.tobytes()
            if token not in cache:
                cache[token]=array({k:u[1](keep) for k,u in estimators.items()})
            v=cache[token]
            runs.append(v)
            if case=='main' or x is not None:
                for j,key in enumerate(names):
                    out['delete'].append(dict(case=case,band=key,width=width,phase=phase,
                                              region=reg,value=v[j,0]))
        runs=np.array(runs)
        se=runs.std(axis=0)*np.sqrt(len(ids)-1)
        crit=t.isf(.0125,len(ids)-1)
        for j,name in enumerate(names):
            for i,term in enumerate(TERMS):
                value=point[j,i]
                error=se[j,i]
                out['grid'].append(dict(case=case,band=name,term=term,width=width,phase=phase,
                       regions=len(ids),value=value,se=error,low=value-crit*error,high=value+crit*error,
                       min_delete=runs[:,j,i].min(),max_delete=runs[:,j,i].max()))
    for (key,term),v in pd.DataFrame(out['grid']).groupby(['band','term'],sort=False):
        out['main'].append(dict(case=case,band=key,term=term,
             primary=int(case=='main' and term=='site' and key in ['all','flat_minus_steep']),
             minimum=v.regions.min(),value=v.value.iloc[0],se=v.se.iloc[0],max_se=v.se.max(),
             low=v.low.min(),high=v.high.max(),min_delete=v.min_delete.min(),max_delete=v.max_delete.max()))
    print(case,len(a),point[:,0],flush=True)
    return out


def run():
    w,_,_,_=b.r.d.collect()
    out={k:[] for k in ['main','grid','support','delete','status']}
    for case in CASES:
        try:
            result=evaluate(case,*data(w,case))
        except (ArithmeticError,np.linalg.LinAlgError) as err:
            if not case.startswith('ow_'):
                raise
            out['status'].append(dict(case=case,ok=0,diagnostic=str(err)))
            print(case,'failed',err,flush=True)
            continue
        for key,table in result.items():
            out[key].extend(table)
        out['status'].append(dict(case=case,ok=1,diagnostic='finished'))
    for name,records in out.items():
        write_csv(ROOT/'results'/('racs_resolution_cells_'+name+'.csv'),pd.DataFrame(records))
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
