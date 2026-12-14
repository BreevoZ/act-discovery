"""Z100. Continuous resolution effects within radio cells and local boundary checks."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_boundary_radio as e,racs_resolution_cells as c
from . import racs_resolved as r

s,m=r.b.s,r.m
TERMS=['site','site_off','match20','reject']
CASES=['main','raw','clip','center','first_size','axis','flux_only','plus_shape','location',
       'change','tight','s_low','s_high','bright','faint','S','M','first','old']
EDGE=[-.15,-.09,-.06,-.04,-.025,-.0125,0.,.0125,.025,.04,.06,.09,.15]
BANDS=['flat','steep']


def collect():
    w,_,_,_=r.d.collect()
    p,ok=e.model()
    bound=e.envelope(w.snr.values,p)
    w['margin']=np.log(w.p_wide.values/bound)
    w['metric']=w.margin if ok else np.log(w.p_wide)
    mismatch=np.mean((w.margin.values>=0.)!=w.resolved.values)
    if ok!=(mismatch<=.01) or not np.isfinite(w.metric).all():
        raise ValueError('revalidate resolution rule')
    return w,ok


def subset(w,case,band):
    g=np.ones(len(w),bool)
    flux=w.F.values
    index=w.A.values
    if case=='first':
        flux=w.flux.values
        index=w.A1.values
    if case=='old':
        g&=w.s10.values
        flux=w.s_flux.values
        index=w.B.values
    g&=(index>=-.5) if band=='flat' else (index<-.5)
    if case in ['S','M']:
        g&=(w.code.values==int(case=='M'))
    if case in ['bright','faint']:
        g&=(flux>=40.) if case=='bright' else (flux<40.)
    if case in ['s_low','s_high']:
        g&=(w.snr.values<200.) if case=='s_low' else (w.snr.values>=200.)
    if case=='center':
        g&=abs(w.metric.values)<.08
    if case=='tight':
        g&=(w.sep.values<=3.)&(w.n_sep.values<=5.)
    return w[g],flux[g],index[g]


def inputs(a,flux,index,case,ok=True):
    fluxterm=np.log(flux/40.)
    col=np.clip(index,-1.9,1.1)+.5
    change=np.clip(a.D.values,-r.b.CAP,r.b.CAP)/.1
    m=a.metric.values/.05
    early=np.log(a.wide.values)/.05
    if case=='first_size':
        m=early
    elif case=='axis':
        m=a.norm_axis.values/.10
    elif case=='clip':
        m=np.clip(m,-1.6,1.6)
    elif case=='raw':
        m=np.log(a.p_wide.values)/.05
    aux=[fluxterm,col]
    if case!='flux_only':
        aux.extend([abs(change),change])
        if case!='first_size':
            aux.append(early)
        aux.extend([np.log(a.noise.values),np.log(a.p_noise.values),a.sep.values,a.p_radius.values,
                a.p_beam1.values,a.p_beam2.values,a.n_compact.values])
    if case=='plus_shape' or not ok:
        v=np.log(a.snr.values/200.)
        aux.extend([v,v*v,a.pa_cos.values,a.pa_sin.values,a.n_sep.values])
    # Standardization rescales nuisance columns only. No truncation of the main margin.
    nuisance=np.column_stack(aux)
    nuisance=(nuisance-nuisance.mean(axis=0))/nuisance.std(axis=0)
    if not np.isfinite(nuisance).all():
        raise ValueError('constant predictive term')
    code=c.labels(a,flux,index,case)
    return m,nuisance,code


def raw_bins(out,w,band):
    m=w.margin.values
    bin_id=np.searchsorted(EDGE,m,side='right')
    for j in range(len(EDGE)+1):
        a=w[bin_id==j]
        if not len(a):
            continue
        out['bins'].append(dict(band=band,idx=j,n=len(a),margin=a.margin.mean(),median=a.margin.median(),
            resolved=a.resolved.sum(),hits=a.site_on.sum(),controls=a.site_off.sum(),
            excess=a.site.mean()*100.,F=a.F.median(),A=a.A.mean(),D=abs(a.D).median(),
            near=a.p_near.median(),width=a.p_wide.mean(),axis=a.norm_axis.mean(),
            first=a.wide.mean(),snr=a.snr.median(),radius=a.p_radius.mean(),code=a.code.mean()))


def estimate(out,a,y,x,code,meta,terms):
    records=[]
    condition=meta['kind']
    if np.any(~np.isfinite(x)) or len(x)<=x.shape[1]:
        raise ValueError('bad matrix')
    for width,phase in s.GRID:
        keys=s.s.region(a.ra.values,width,phase)
        h=m.moments(x,y,code,keys)
        values=h.solve(list(range(x.shape[1])))[:,:len(terms)]
        n=len(h.groups)
        if (width,phase)==s.GRID[0]:
            _,direct=r.explicit(x,code,y)
            np.testing.assert_allclose(values[0,0],direct,atol=1.e-7,rtol=1.e-9)
        se=values[1:].std(axis=0)*np.sqrt(n-1.)
        crit=t.isf(.0125,n-1)
        for i,key in enumerate(terms):
            for j,response in enumerate(TERMS):
                if condition=='local' and j>0 and i>0:
                    continue
                primary=int(condition=='slope' and meta['case']=='main' and meta['band']=='flat' and
                            key=='continuous' and response=='site')
                aux=dict(**meta,term=key,outcome=response,n=len(x),cells=len(np.unique(code)),
                         primary=primary,width=width,phase=phase,regions=n)
                v=values[:,i,j]
                sigma=se[i,j]
                records.append(dict(**aux,value=v[0],se=sigma,low=v[0]-crit*sigma,high=v[0]+crit*sigma,
                          min_delete=v[1:].min(),max_delete=v[1:].max()))
                if primary or (condition=='local' and j==i==0 and meta['case']=='main'):
                    out['delete'].extend(dict(**aux,region=g,value=z)
                                  for g,z in zip(h.groups,v[1:],strict=True))
    if meta['case']=='main':
        out['grid'].extend(records)
    for (key,name),t0 in pd.DataFrame(records).groupby(['term','outcome'],sort=False):
        j=t0.iloc[0]
        out['main'].append(dict(**meta,term=key,outcome=name,n=len(x),cells=j.cells,
                 primary=j.primary,minimum=t0.regions.min(),value=j.value,se=j.se,max_se=t0.se.max(),
                 low=t0.low.min(),high=t0.high.max(),min_delete=t0.min_delete.min(),max_delete=t0.max_delete.max()))


def slopes(out,w,band,case,ok):
    a,f,alpha=subset(w,case,band)
    y=a[TERMS].values*100.
    m,q,code=inputs(a,f,alpha,case,ok)
    meta=dict(band=band,case=case,kind='slope',window=0.)
    estimate(out,a,y,np.c_[m,q],code,meta,['continuous'])
    if case!='main':
        return
    raw_bins(out,a,band)
    z=a.resolved.values
    meta['kind']='segmented'
    estimate(out,a,y,np.c_[z,m*(1-z),m*z,q],code,meta,['step','left','right'])


def local(out,w,band,win,case):
    a,f,alpha=subset(w,'main',band)
    mask=abs(a.margin.values)<win
    if case=='donut':
        mask&=abs(a.margin.values)>=.001
    a=a[mask]
    m=a.margin.values/.05
    y=a[TERMS].values*100.
    z=a.resolved.values if case!='measured' else (m>=0.).astype(float)
    g=np.log(f[mask]/40.)
    v=np.clip(alpha[mask],-1.9,1.1)+.5
    x=np.c_[z,m*(1-z),m*z]
    code=a.code.values
    if case!='unadjusted':
        x=np.c_[x,g,g*g,v,v*v,v*g]
    if case=='additional':
        t=np.clip(a.D.values,-r.b.CAP,r.b.CAP)/.1
        x=np.c_[x,t,abs(t),a.wide.values/.05,a.p_beam1.values,a.p_beam2.values,np.log(a.p_noise.values)]
    meta=dict(band=band,case=case,kind='local',window=win)
    estimate(out,a,y,x,code,meta,['step','left','right'])


def run():
    w,ok=collect()
    out={k:[] for k in ['main','grid','delete','bins']}
    for band in BANDS:
        for case in CASES:
            slopes(out,w,band,case,ok)
        if ok:
            for win in [.0125,.02,.03,.04,.06,.08]:
                for case in ['main','unadjusted','additional','measured','donut']:
                    local(out,w,band,win,case)
        print(band,'complete',flush=True)
    for name,records in out.items():
        e.write(name,records)
    print(pd.DataFrame(out['main']).query('primary==1').to_string(index=False))


if __name__=='__main__':
    run()
