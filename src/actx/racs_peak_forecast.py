"""Z112. Spatial out-of-fold comparison of matched-beam peak and total color."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.stats import t
from scipy.special import expit
from . import racs_peak_data as a

d,f=a.d,a.f
BANDS=['all','flat','steep']
SCORES=['log','brier']
LIMITS=np.array([0.,.005,.01,.02,.05,.10,.20,.40,.60,.80,.95,1.])


def bands(v):
    flat=v.alphaT.values>=-.5
    return [np.ones(len(v),bool),flat,~flat]


def summarize(pred,y,sets,comparisons):
    """Paired gain in thousandths of a nat and thousandths of Brier score."""
    loss=f.losses(pred,y)[:,:,:2]
    gain=np.stack([loss[:,j]-loss[:,i] for i,j in comparisons],axis=1)
    return 1000.*np.stack([gain[g].mean(axis=0) for g in sets])


def details(out,meta,v,y,fold,sets,pred,coeff,names,mats):
    for i,key in enumerate(names):
        eta=pred[:,i]
        p=expit(eta)
        edges=np.searchsorted(LIMITS[1:-1],p,side='right')
        for k in np.unique(edges):
            j=edges==k
            out['calibration'].append(dict(**meta,model=key,lo=LIMITS[k],hi=LIMITS[k+1],
                    n=j.sum(),events=y[j].sum(),mean=p[j].mean(),rate=y[j].mean()))
        for g in np.unique(fold):
            phi=coeff[g,i]
            applied=mats[i][fold==g]@phi
            np.testing.assert_allclose(applied,eta[fold==g],rtol=0.,atol=1.e-10)
            train=mats[i][fold!=g]
            grad=train.T@(y[fold!=g]-expit(train@phi))-np.r_[0.,phi[1:]]
            if abs(grad).max()>1.1e-7:
                raise ArithmeticError('fit not converged')
            for j,val in enumerate(phi):
                out['coefficients'].append(dict(**meta,fold=g,model=key,column=j,value=val))
    loss=f.losses(pred,y)
    for g in [-1,*np.unique(fold)]:
        for band,k in zip(BANDS,sets,strict=True):
            j=k if g<0 else k&(fold==g)
            if not j.any():
                continue
            obs=y[j]
            for model,q in zip(names,loss[j].mean(axis=0),strict=True):
                out['fold'].append(dict(**meta,model=model,band=band,fold=g,n=j.sum(),
                       events=obs.sum(),log=q[0],brier=q[1],prediction=q[2],bias=q[2]-obs.mean()))
    if 'total' in names and 'color' in names:
        net=loss[:,names.index('total'),0]-loss[:,names.index('color'),0]
        k=v.K.values
        subs=[('hit',y>0.),('miss',y==0.),('strong',abs(k)>.15),('ordinary',abs(k)<=.15),
             ('to_flat',(v.alphaP.values>=-.5)&~sets[1]),('to_steep',(v.alphaP.values<-.5)&sets[1]),
             ('same_spectrum',(v.alphaP.values>=-.5)==sets[1]),('low1_close',v.wide.values>=1.10),
             ('mid0',v.mid_flag.values==0),('mid1',v.mid_flag.values==1),
             ('Dsmall',abs(v.D.values)<.05),('Dlarge',abs(v.D.values)>=.05)]
        order=np.argsort(-abs(net),kind='stable')
        rank=np.empty(len(order),int)
        rank[order]=np.arange(len(order))
        subs.extend([('top10',rank<10),('rest10',rank>=10)])
        for name,g in subs:
            if g.any():
                out['parts'].append(dict(**meta,subset=name,n=g.sum(),events=y[g].sum(),
                     gain=net[g].sum(),average=1000.*net[g].mean(),min=net[g].min(),max=net[g].max()))


def estimate(v,y,area,case='main',mats=None,names=a.MODELS,comparisons=a.GAINS,contiguous=False):
    out={k:[] for k in ['main','grid','delete','fold','calibration','coefficients','parts']}
    if mats is None:
        mats=a.designs(v)
    if len(names)!=len(mats) or len(set(names))!=len(names):
        raise ValueError('design names')
    choices=[(names.index(model),names.index(base)) for model,base in comparisons]
    meta=dict(area=area,case=case)
    groups=bands(v)
    ra=v.ra.values
    fold=d.s.s.region(ra,72) if contiguous else d.s.s.region(ra,18)%5
    use=np.ones(len(v),bool)
    if len(np.unique(fold))<2:
        raise ValueError('one fold')
    pred,warm=f.predict(mats,y,fold,use)
    details(out,meta,v,y,fold,groups,pred,warm,names,mats)
    point=summarize(pred,y,groups,choices)
    print(area,case,len(y),int(y.sum()),np.round(point[0,:,0],4),flush=True)
    cache={}
    stats=[]
    for width,phase in d.s.GRID:
        reg=d.s.s.region(ra,width,phase)
        ids=np.unique(reg)
        if len(ids)<3:
            raise ValueError('too few regions')
        col=[]
        for k in ids:
            keep=reg!=k
            sig=np.packbits(keep).tobytes()
            if sig not in cache:
                local,_=f.predict(mats,y,fold,keep,warm)
                if not cache:
                    check,_=f.predict(mats,y,fold,keep)
                    np.testing.assert_allclose(local,check,atol=1.e-6)
                cache[sig]=summarize(local,y[keep],[g[keep] for g in groups],choices)
            col.append(cache[sig])
        tab=np.stack(col)
        df=len(ids)-1
        error=tab.std(axis=0)*np.sqrt(df)
        span=t.isf(.0125,df)*error
        low=point-span
        high=point+span
        stats.append([error,low,high,tab.min(axis=0),tab.max(axis=0)])
        loc=dict(**meta,width=width,phase=phase,blocks=len(ids))
        for j,(model,base) in enumerate(comparisons):
            out['grid'].append(dict(**loc,model=model,base=base,band='all',score='log',
                    value=point[0,j,0],se=error[0,j,0],low=low[0,j,0],high=high[0,j,0]))
            if j==0:
                for k,trial in zip(ids,tab,strict=True):
                    out['delete'].append(dict(**loc,model=model,base=base,block=k,count=(reg==k).sum(),
                               log=trial[0,j,0],flat=trial[1,j,0],steep=trial[2,j,0],brier=trial[0,j,1]))
    stats=np.array(stats)
    if not np.isfinite(stats).all():
        raise ValueError('invalid loss')
    for i,band in enumerate(BANDS):
        for j,(model,base) in enumerate(comparisons):
            for k,score in enumerate(SCORES):
                primary=(area in ['north','south'] and case=='main' and i==k==j==0)
                h=stats[:,:,i,j,k]
                out['main'].append(dict(**meta,model=model,base=base,band=band,score=score,
                     primary=int(primary),value=point[i,j,k],se=h[:,0].max(),
                     low=h[:,1].min(),high=h[:,2].max(),min_delete=h[:,3].min(),max_delete=h[:,4].max()))
    return out


def save(runs,prefix=''):
    for key in runs[0]:
        rows=[r for h in runs for r in h[key]]
        if not rows:
            continue
        if key=='main':
            tab=pd.DataFrame(rows)
            print(tab[(tab.band=='all')&(tab.score=='log')&(tab.model=='color')].round(4).to_string(index=False))
            if not prefix and tab.primary.sum()!=2:
                raise ArithmeticError('wrong primary count')
        a.write(prefix+key,rows)


def run():
    w=a.collect()
    def analyze(area):
        v,y=a.sky(w,area)
        return estimate(v,y,area)
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=list(pool.map(analyze,['north','south']))
    save(runs)


if __name__=='__main__':
    run()
