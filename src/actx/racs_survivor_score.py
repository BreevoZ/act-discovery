"""Z94. Hold out source-mask labels before ranking the ACT radio survivor sample."""
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t
from . import racs_survivor as m,racs_increment as inc
from .radio_direct import matched

b=m.b
CUTS=[5,10,20]
LABELS=[(k,r,'pair') for k in b.MAPS for r in b.RADII]+[('y4',2.1,'on'),('y4',2.1,'ref')]


def data():
    w,z=b.d.collect()
    w=b.enrich(w)
    v,raw=b.d.a.collect()
    scene=b.s.scene(v,raw)
    i=w['index'].values
    good,y=b.s.labels(scene,scene['idx'][i],'main')
    np.testing.assert_array_equal(v['id'][i],w.r1)
    np.testing.assert_array_equal(z['flags'],scene['flags'][scene['idx'][i]])
    if not good.all():
        raise ValueError('ineligible anchor')
    w['site']=y['site_on']
    w['act']=True
    w['off']=y['site_off']
    return w,z


def extract(w,z,key,case):
    v=inc.b.select(w,key)
    a=v[v.found]
    area='north' if key=='both' else key
    good,controls=b.support(w,z,area,case)
    use=good[a.index]
    if (a.y.values[use]>0.).any():
        raise ValueError('event in survivor sample')
    i=a.index[use]
    cols=np.r_[0,5:9] if case=='ref24' else np.r_[0,1:5]
    val=matched(z['field'][i][:,cols],controls[i])
    y=np.c_[val[:,2].reshape(len(i),12),val[:,0,0,1],val[:,1,0,1]]
    np.testing.assert_allclose(y[:,1],y[:,-2]-y[:,-1],atol=1.e-12,rtol=1.e-12)
    return a,use,y


def select(scores,fold,uid,cuts):
    """Remove exactly floor(p * n / 100) in each test fold using a stable ID tie break."""
    if not np.isfinite(scores).all() or not np.isin(cuts,np.arange(1,100)).all():
        raise ValueError('rank support')
    n,k=scores.shape
    mask=np.zeros((len(cuts),n,k),bool)
    for j in np.unique(fold):
        ii=np.flatnonzero(fold==j)
        order=np.lexsort((np.broadcast_to(uid[ii],(n,len(ii))),-scores[:,ii]),axis=1)
        for h,p in enumerate(cuts):
            top=ii[order[:,:len(ii)*p//100]]
            mask[h,np.arange(n)[:,None],top]=True
    if not np.all(mask.sum(axis=2)==mask.sum(axis=2)[:,0,None]):
        raise ArithmeticError('unequal cuts')
    return mask


def rankings(a,key,eta,ix):
    scores={'F':a.F.values[ix]}
    for col,name in [('s','S843'),('n','N1400')]:
        if col in inc.b.tags(key):
            scores[name]=a[col+'_flux'].values[ix]
    scores.update(prior=eta[0],signed=eta[1],full=eta[2])
    return scores


def means(y,removed):
    n,r,k=removed.shape
    flat=removed.reshape(-1,k)
    tot=flat.astype(float)@y
    count=flat.sum(axis=1)[:,None]
    if np.any(count==0.) or np.any(count==k):
        raise ValueError('empty rank group')
    kept=(y.sum(axis=0)-tot)/(k-count)
    return kept.reshape(n,r,-1),(tot/count).reshape(n,r,-1)


def evaluate(a,use,y,key,fold,x,keep,cuts,out=None,meta=None,cache=None):
    t=use[keep]
    i=np.flatnonzero(keep&use)
    if not np.isin(fold[i],np.unique(fold[keep])).all():
        raise ValueError('fold alignment')
    obs=a.y.values
    if cache is None:
        eta=inc.predict(x,obs,fold,keep)
    else:
        label=keep.tobytes()
        if label not in cache:
            cache[label]=inc.predict(x,obs,fold,keep)
        eta=cache[label]
    scores=rankings(a,key,eta[:,t],i)
    names=list(scores)
    y0=y[keep[use]]
    if len(y0)!=len(i):
        raise ArithmeticError('map alignment')
    mask=select(np.stack(list(scores.values())),fold[i],a.r1.values[i],cuts)
    kept,drop=means(y0,mask)
    average=y0.mean(axis=0)
    if out is not None:
        lp=(obs[keep]*eta[2]-np.logaddexp(0.,eta[2])).mean()
        prob=expit(eta[2,t])
        flux=a.F.values[i]
        delta=abs(a.D.values[i])
        for h,cut in enumerate(cuts):
            for j,name in enumerate(names):
                ok=mask[h,j]
                full=mask[h,-1]
                out['risk'].append(dict(**meta,fraction=cut,rule=name,n=len(i),dropped=ok.sum(),
                         shared=(full&ok).sum(),train_pool=len(keep),events=obs.sum(),loss=-lp,
                         all_y=average[1],retain_y=kept[h,j,1],removed_y=drop[h,j,1],
                         all_sd=y0[:,1].std(ddof=1),retain_sd=y0[~ok,1].std(ddof=1),
                         retain_median=np.median(y0[~ok,1]),removed_median=np.median(y0[ok,1]),
                         all_F=flux.mean(),retain_F=flux[~ok].mean(),removed_F=flux[ok].mean(),
                         retain_D=delta[~ok].mean(),removed_D=delta[ok].mean(),
                         p_retain=prob[~ok].mean(),p_removed=prob[ok].mean()))
    result={}
    for h,cut in enumerate(cuts):
        for j,name in enumerate(names):
            result[cut,name,'unfiltered']=kept[h,j]-average
            if name!='full':
                result[cut,'full',name]=kept[h,-1]-kept[h,j]
                np.testing.assert_allclose(result[cut,'full',name],
                      (drop[h,j]-drop[h,-1])*mask[h,j].sum()/(~mask[h,j]).sum(),atol=1.e-10)
    return result


def forecast(w,z,key,out):
    cache={}
    cache_id=None
    for case in ['main','clear6','ref24','no_cluster']:
        a,use,y=extract(w,z,key,case)
        ra=a.ra.values
        fold=inc.partition(ra,'main')
        x=inc.b.design(a,key)[0]
        if cache_id is None:
            cache_id=a.r1.values,x,a.y.values
        for t0,t1 in zip([a.r1.values,x,a.y.values],cache_id,strict=True):
            np.testing.assert_array_equal(t0,t1)
        meta=dict(area=key,case=case)
        cuts=CUTS if case=='main' else [10]
        point=evaluate(a,use,y,key,fold,x,np.ones(len(a),bool),cuts,out,meta,cache)
        grid=[]
        for width,offset in b.s.GRID:
            region=b.s.s.region(ra,width,offset)
            ids=np.unique(region)
            results=[evaluate(a,use,y,key,fold,x,region!=g,cuts,cache=cache) for g in ids]
            k=len(ids)
            crit=t.isf(.0125,k-1)
            for code,v in point.items():
                cut,rank,ref=code
                deletion=np.stack([r[code] for r in results])
                se=deletion.std(axis=0)*np.sqrt(k-1.)
                for j,(layer,r,slot) in enumerate(LABELS):
                    if j!=1 and not (cut==10 and case=='main' and rank=='full' and ref in ['F','unfiltered']):
                        continue
                    row=dict(**meta,rule=rank,reference=ref,fraction=cut,layer=layer,radius=r,slot=slot)
                    grid.append(dict(**row,width=width,offset=offset,regions=k,used=use.sum(),
                                value=v[j],se=se[j],low=v[j]-crit*se[j],high=v[j]+crit*se[j],
                                min_delete=deletion[:,j].min(),max_delete=deletion[:,j].max()))
                    if j==1 and cut==10 and case=='main' and rank=='full':
                        out['delete'].extend(dict(**row,width=width,offset=offset,region=g,value=h)
                                      for g,h in zip(ids,deletion[:,j],strict=True))
        out['grid'].extend(t0 for t0 in grid if t0['layer']=='y4' and t0['radius']==2.1 and t0['slot']=='pair')
        for labels,tab in pd.DataFrame(grid).groupby(['rule','reference','fraction','layer','radius','slot'],
                                                     sort=False):
            rule,reference,fraction,layer,radius,slot=labels
            focus=int(case=='main' and key in ['south','north'] and
                   labels==('full','F',10,'y4',2.1,'pair'))
            row=tab.iloc[0]
            out['main'].append(dict(**meta,rule=rule,reference=reference,fraction=fraction,primary=focus,
                   layer=layer,radius=radius,slot=slot,used=use.sum(),minimum=tab.regions.min(),
                   value=row.value,se=row.se,max_se=tab.se.max(),low=tab.low.min(),high=tab.high.max(),
                   min_delete=tab.min_delete.min(),max_delete=tab.max_delete.max()))
        print(key,case,use.sum(),len(cache),flush=True)


def run():
    w,z=data()
    out={k:[] for k in ['risk','main','grid','delete']}
    for key in ['south','north','both']:
        forecast(w,z,key,out)
    for k,rows in out.items():
        b.d.write('score_'+k,rows)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
