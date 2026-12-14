"""Z113. Decompose the gain from substituting two radio peaks."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.special import expit
from . import racs_peak_forecast as z
from .compact import ROOT,write_csv

a,d,f=z.a,z.d,z.f
STATES={'TT':(0.,0.),'PT':(1.,0.),'TP':(0.,1.),'PP':(1.,1.)}
STATS=['log','brier']


def save(key,runs):
    for table in runs[0]:
        data=pd.DataFrame([r for run in runs for r in run[table]])
        write_csv(ROOT/'results'/('racs_'+key+'_'+table+'.csv'),data)
        if table=='main':
            print(data[(data.score=='log')&(data.primary==1)].round(5).to_string(index=False),flush=True)


def mixed(v,x,y):
    first=v.flux.values*np.exp(-x*np.log(v.wide.values))
    second=v.mid_flux.values*np.exp(-y*np.log(v.mid_wide.values))
    return a.base(first,np.log(second/first)/a.L)


def weights(names,terms):
    if len(set(names))!=len(names):
        raise ValueError('nonunique model')
    w=np.zeros((len(terms),len(names)))
    for i,col in enumerate(terms.values()):
        for name,val in col.items():
            w[i,names.index(name)]=val
    if not (np.allclose(w.sum(axis=1),0.) and np.all(np.max(abs(w),axis=1)>0.)):
        raise ValueError('invalid contrast')
    return w


def analyze(v,y,meta,models,terms,primary=(),check=None):
    """Form all loss contrasts in paired folds, including every deletion."""
    out={k:[] for k in ['fold','main','grid','delete','calibration']}
    names=list(models)
    mats=list(models.values())
    factors=weights(names,terms)
    if not set(primary)<=set(terms) or not all(np.isfinite(x).all() for x in mats):
        raise ValueError('profile')
    ra=v.ra.values
    fold=d.s.s.region(ra,18)%5
    keep=np.ones(len(ra),bool)
    pred,warm=f.predict(mats,y,fold,keep)
    losses=f.losses(pred,y)
    def contrasts(loss):
        q=factors@loss[:,:2]*1000.
        if check is not None:
            check(dict(zip(terms,q,strict=True)))
        return q
    point=contrasts(losses.mean(axis=0))
    for j,name in enumerate(names):
        for g in [-1,*np.unique(fold)]:
            h=keep if g<0 else fold==g
            loss=losses[h,j].mean(axis=0)
            out['fold'].append(dict(**meta,model=name,fold=g,n=h.sum(),events=int(y[h].sum()),
                   log=loss[0],brier=loss[1],prediction=loss[2],bias=loss[2]-y[h].mean()))
            if g>=0:
                x=mats[j][~h]
                p=warm[g,j]
                grad=x.T@(y[~h]-expit(x@p))-np.r_[0.,p[1:]]
                if abs(grad).max()>1.e-7:
                    raise ArithmeticError('convergence')
        b=np.searchsorted(z.LIMITS[1:-1],losses[:,j,2],side='right')
        for k in np.unique(b):
            h=b==k
            out['calibration'].append(dict(**meta,model=name,lo=z.LIMITS[k],hi=z.LIMITS[k+1],
                n=h.sum(),events=int(y[h].sum()),mean=losses[h,j,2].mean(),rate=y[h].mean()))
    memo={}
    stats=[]
    for width,phase in d.s.GRID:
        reg=d.s.s.region(ra,width,phase)
        ids=np.unique(reg)
        if len(ids)<3:
            raise ValueError('too few regions')
        loc=dict(**meta,width=width,phase=phase,blocks=len(ids))
        vals=[]
        for k in ids:
            good=reg!=k
            sig=np.packbits(good).tobytes()
            if sig not in memo:
                calc,_=f.predict(mats,y,fold,good,warm)
                if not memo:
                    cold,_=f.predict(mats,y,fold,good)
                    np.testing.assert_allclose(calc,cold,atol=1.e-6)
                memo[sig]=contrasts(f.losses(calc,y[good]).mean(axis=0))
            vals.append(memo[sig])
            out['delete'].append(dict(**loc,block=k,n=good.sum(),
                 **{term:p[0] for term,p in zip(terms,vals[-1],strict=True)}))
        data=np.array(vals)
        df=len(ids)-1
        se=data.std(axis=0)*np.sqrt(df)
        half=t.isf(.0125,df)*se
        stats.append([se,point-half,point+half,data.min(axis=0),data.max(axis=0)])
        for i,key in enumerate(terms):
            out['grid'].append(dict(**loc,term=key,value=point[i,0],se=se[i,0],
                  low=point[i,0]-half[i,0],high=point[i,0]+half[i,0]))
    stats=np.array(stats)
    if not np.isfinite(stats).all():
        raise ArithmeticError('nonfinite score')
    for i,key in enumerate(terms):
        for j,score in enumerate(STATS):
            val=stats[:,:,i,j]
            out['main'].append(dict(**meta,term=key,score=score,primary=int(key in primary and j==0),
                value=point[i,j],se=val[:,0].max(),low=val[:,1].min(),high=val[:,2].max(),
                min_delete=val[:,3].min(),max_delete=val[:,4].max()))
    return out


TERMS=dict(low=dict(TT=.5,PT=-.5,TP=.5,PP=-.5),
           mid=dict(TT=.5,PT=.5,TP=-.5,PP=-.5),
           diff=dict(PT=1.,TP=-1.),
           net=dict(TT=1.,PP=-1.),
           low_first=dict(TT=1.,PT=-1.),
           mid_first=dict(TT=1.,TP=-1.),
           low_last=dict(TP=1.,PP=-1.),
           mid_last=dict(PT=1.,PP=-1.),
           interaction=dict(PT=1.,TP=1.,TT=-1.,PP=-1.))


def identities(s):
    np.testing.assert_allclose(s['mid']+s['low'],s['net'],atol=1.e-10)
    np.testing.assert_allclose(s['mid']-s['low'],s['diff'],atol=1.e-10)
    np.testing.assert_allclose(s['low_last']-s['low_first'],s['interaction'],atol=1.e-10)
    np.testing.assert_allclose(s['mid_last']-s['mid_first'],s['interaction'],atol=1.e-10)


def one(w,area):
    v,y=a.sky(w,area)
    mats={k:mixed(v,*p) for k,p in STATES.items()}
    t,_,peak,*_=a.designs(v)
    np.testing.assert_allclose(mats['TT'],t,atol=1.e-12)
    np.testing.assert_allclose(mats['PP'],peak,atol=1.e-12)
    act=area in ['north','south']
    res=analyze(v,y,dict(area=area),mats,TERMS,['diff'] if act else [],identities)
    path='racs_peak_'+('' if act else 'checks_')+'main.csv'
    prev=pd.read_csv(ROOT/'results'/path)
    match=prev[(prev.area==area)&(prev.band=='all')&(prev.model=='peak')&(prev.base=='total')&
               prev.case.isin(['main','external'])]
    for row in res['main']:
        if row['term']=='net':
            ref=match.loc[match.score==row['score']].iloc[0]
            for k in ['value','low','high','min_delete','max_delete']:
                np.testing.assert_allclose(row[k],ref[k],atol=1.e-6,rtol=0.)
    return res


def run():
    w=a.collect(True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=list(pool.map(lambda area:one(w,area),a.AREAS))
    save('peak_bands',runs)


if __name__=='__main__':
    run()
