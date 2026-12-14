"""Z103. Train on ACT in the north. Freeze all coefficients before southern evaluation."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t
from . import racs_mid_sample as d,racs_boundary_forecast as f

e=f.r.e
AREAS=['south','spt']
CASES=['main','flex','shape','linear','raw','extended']
BANDS=['flat','steep','all']
BUDGET=[.05,.1,.2,.4]
SCORES=['log','brier','precision05','precision10','precision20','precision40']


def sample():
    w,_=d.collect()
    w=w[d.eligible(w)].copy().reset_index(drop=True)
    w['snr']=w.p_flux/w.p_wide/w.p_noise
    model,ok=e.model()
    if not ok:
        raise ValueError('unvalidated envelope')
    w['metric']=np.log(w.p_wide/e.envelope(w.snr.values,model))
    x=e.b.matched()
    idx=w['index'].values
    np.testing.assert_allclose(w.snr,x['p_peak'][idx]/x['p_noise'][idx],atol=1.e-11)
    for name,vec in [('cos',np.cos),('sin',np.sin)]:
        w['pa_'+name]=vec(2.*np.deg2rad(x['pa'][idx]))
    w['axis']=x['p_axis'][idx]/np.sqrt(w.p_beam1*w.p_beam2)
    if np.any(w.north&(w.south|w.spt)) or not w.r1.is_unique:
        raise ValueError('training overlap')
    if (w.north.sum(),w.south.sum(),w.spt.sum())!=(9549,8665,7041):
        raise ValueError('Z101 samples')
    return w


def features(w,case):
    if case not in CASES:
        raise ValueError('specification')
    if case=='raw':
        w=w.assign(metric=np.log(w.p_wide))
    x=f.features(w,w.Am.values,case,False)
    if case not in ['shape','extended']:
        return x
    # Extra information measured outside low2, in both null and width models.
    mid=np.clip(np.log(w.mid_wide.values)/.05,-3.,3.)
    c=np.clip(w.Am.values,-1.8,.9)+.7
    a=abs(np.clip(w.D.values,-.4,.4))/.1
    add=[mid,mid*mid,mid*c,w.mid_flag.values,w.mid_sep.values/2.,w.pa_cos.values,w.pa_sin.values,
         np.log(w.p_noise.values/.25)*c,(w.p_beam1.values-13.)*c,a*a,a*mid]
    if case=='extended':
        # Axis information competes directly with the continuous flux ratio.
        q=np.clip(w.axis.values,0.,1.)/.25
        add.extend([q,q*q,q*c,q*a])
    return [np.column_stack([mat,*add]) for mat in x]


def precision(y,pred,budget):
    """Fractions recovered for equal numbers of screened sources. Deterministic tie rule."""
    if not 0.<budget<1. or not np.isfinite(pred).all():
        raise ValueError('screening')
    n=max(1,int(np.floor(len(y)*budget)))
    order=np.argsort(-pred,axis=0,kind='stable')
    return y[order[:n]].mean(axis=0)


def evaluate(y,pred,flat):
    out=[]
    for band in [flat,~flat,np.ones(len(y),bool)]:
        p=pred[band]
        t=y[band]
        loss=f.losses(p,t).mean(axis=0)
        rank=np.column_stack([precision(t,p,k) for k in BUDGET])
        out.append(np.column_stack([loss,rank]))
    return np.stack(out)


def delta(risk):
    v=np.concatenate([-1000.*risk[:,:,:2],100.*risk[:,:,3:]],axis=-1)
    return np.stack([v[:,f.MODELS.index(model)]-v[:,f.MODELS.index(base)]
                     for model,base in f.GAINS],axis=1)


def learn(x,y,train,warm=None):
    return [f.fit(h[train],y[train],None if warm is None else warm[j]) for j,h in enumerate(x)]


def apply(x,coeff,test):
    return np.column_stack([h[test]@beta for h,beta in zip(x,coeff,strict=True)])


def diagnostics(out,area,case,t,y,pred,risk):
    flat=t.Am.values>=-.5
    for i,band in enumerate(BANDS):
        mask=[flat,~flat,np.ones(len(y),bool)][i]
        obs=y[mask]
        for j,model in enumerate(f.MODELS):
            logits=pred[mask,j]
            prob=expit(logits)
            # These two local recalibration parameters are diagnostics only.
            b0=f.fit(np.c_[np.ones(len(obs)),logits],obs)
            a=risk[i,j]
            row=dict(area=area,case=case,band=band,model=model,n=len(obs),hits=obs.sum(),
                     log=a[0],brier=a[1],rate=obs.mean(),prediction=a[2],
                     bias=a[2]-obs.mean(),intercept=b0[0],slope=b0[1])
            for k,r in enumerate(BUDGET):
                n=int(np.floor(r*len(obs)))
                hits=round(a[k+3]*n)
                out['budget'].append(dict(area=area,case=case,band=band,model=model,budget=r,
                      total=len(obs),count=n,hits=hits,precision=a[k+3],recall=hits/obs.sum()))
            out['risk'].append(row)
            if case=='main':
                edges=[0.,.02,.05,.1,.2,.4,.6,.8,1.]
                ids=np.searchsorted(edges[1:-1],prob,side='right')
                for k in np.unique(ids):
                    h=ids==k
                    out['calibration'].append(dict(area=area,band=band,model=model,
                       lo=edges[k],hi=edges[k+1],n=h.sum(),events=obs[h].sum(),
                       mean=prob[h].mean(),rate=obs[h].mean()))
    if case!='main':
        return
    losses=f.losses(pred,y)
    col=losses[:,0,0]-losses[:,2,0]
    z=t.resolved.values
    other='spt' if area=='south' else 'south'
    other_event=t.spt_sync_on.values if area=='south' else t.act_site_on.values
    joint=t[other].values
    h=t.F.values
    tests={'flat':flat,'steep':~flat,'bright':flat&(h>=40.),'faint':flat&(h<40.),
           'high_snr':flat&(t.snr.values>=200.),'low_snr':flat&(t.snr.values<200.),
           'narrow_beam':flat&(t.p_beam1.values<=13.),'wide_beam':flat&(t.p_beam1.values>13.),
           'quiet':flat&(abs(t.D.values)<.05),'large':flat&(abs(t.D.values)>=.05),
           'mid_flag0':flat&(t.mid_flag.values==0),'mid_flag1':flat&(t.mid_flag.values==1),
           'flag0':flat&(z==0),'flag1':flat&(z==1),'off_sky':flat&~joint,
           'rare_removed':flat&(abs(t.metric.values)<.08)}
    for local in [0.,1.]:
        for alt in [0.,1.]:
            tests[f'event{int(local)}_other{int(alt)}']=flat&joint&(y==local)&(other_event==alt)
    for reg in np.unique(d.s.s.region(t.ra.values)):
        tests['region'+str(reg)]=flat&(d.s.s.region(t.ra.values)==reg)
    for name,sel in tests.items():
        if not sel.any():
            continue
        out['parts'].append(dict(area=area,part=name,n=sel.sum(),hits=y[sel].sum(),
            avg=1000.*col[sel].mean(),total=col[sel].sum(),minimum=col[sel].min(),
            maximum=col[sel].max(),medianF=np.median(h[sel]),mean_snr=t.snr.values[sel].mean()))


def analyze(w,case):
    out={k:[] for k in ['main','risk','budget','calibration','parts','grid','delete']}
    x=features(w,case)
    north=w.north.values
    ytrain=w.act_site_on.values
    coeff=learn(x,ytrain,north)
    ra=w.ra.values
    fits={}
    for area in AREAS:
        mask=w[area].values
        use=north|mask
        t0=w[mask]
        target=w.act_site_on.values if area=='south' else w.spt_sync_on.values
        flat=w.Am.values>=-.5
        pred=apply(x,coeff,mask)
        risk=evaluate(target[mask],pred,flat[mask])
        diagnostics(out,area,case,t0,target[mask],pred,risk)
        point=delta(risk)
        rows=[]
        cache={}
        for width,phase in d.s.GRID:
            region=d.s.s.region(ra,width,phase)
            ids=np.unique(region[use])
            samples=[]
            for reg in ids:
                keep=region!=reg
                signature=(keep&use).tobytes()
                if signature not in cache:
                    train=north&keep
                    test=mask&keep
                    key=train.tobytes()
                    if key not in fits:
                        fits[key]=learn(x,ytrain,train,coeff)
                        if len(fits)==1:
                            alt=learn(x,ytrain,train)
                            np.testing.assert_allclose(apply(x,alt,test),apply(x,fits[key],test),atol=1.e-6)
                    pred=apply(x,fits[key],test)
                    cache[signature]=delta(evaluate(target[test],pred,flat[test]))
                samples.append(cache[signature])
            values=np.stack(samples)
            se=values.std(axis=0)*np.sqrt(len(ids)-1)
            critical=t.isf(.0125,len(ids)-1)
            for i,band in enumerate(BANDS):
                for j,(model,base) in enumerate(f.GAINS):
                    for h,key in enumerate(SCORES):
                        main=int(case=='main' and i==j==h==0)
                        meta=dict(area=area,case=case,band=band,model=model,base=base,score=key,
                                  primary=main,width=width,phase=phase,regions=len(ids))
                        v=point[i,j,h]
                        u=values[:,i,j,h]
                        err=se[i,j,h]
                        rows.append(dict(**meta,value=v,se=err,low=v-critical*err,high=v+critical*err,
                                         min_delete=u.min(),max_delete=u.max()))
                        if main:
                            out['delete'].extend(dict(**meta,reg=g,value=v0)
                                            for g,v0 in zip(ids,u,strict=True))
        if case=='main':
            out['grid'].extend(rows)
        for (band,model,base,key),tab in pd.DataFrame(rows).groupby(['band','model','base','score'],sort=False):
            v=tab.iloc[0]
            out['main'].append(dict(area=area,case=case,band=band,model=model,base=base,score=key,
                     primary=v.primary,minimum=tab.regions.min(),value=v.value,se=v.se,max_se=tab.se.max(),
                     low=tab.low.min(),high=tab.high.max(),min_delete=tab.min_delete.min(),
                     max_delete=tab.max_delete.max()))
        print(case,area,len(fits),len(cache),point[0,0],flush=True)
    return out


def run():
    w=sample()
    with ThreadPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(lambda case:analyze(w,case),CASES))
    for name in results[0]:
        rows=[row for h in results for row in h[name]]
        e.write('transfer_'+name,rows)
        if name=='main':
            print(pd.DataFrame(rows).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
