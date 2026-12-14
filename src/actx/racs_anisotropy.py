"""Z111. Apparent anisotropy at comparable brightness and total to peak excess."""
import numpy as np
import pandas as pd
from . import racs_repeat_act as b,racs_boundary_radio as e,within_project as p
from .compact import ROOT,write_csv

a,c=b.a,b.c
TESTS=['excess','on','off']
CASES=['main','uncontrolled','flux_cells','add_area','additive','fine','coarse',
       'ratio','trace','clip','trim','first','mid','both','sky','snr','beam','observed',
       'change','S','M','low_snr','high_snr','away','no_at20','measured','angle','local']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_anisotropy_'+key+'.csv'),pd.DataFrame(rows))


def collect():
    w=a.collect()
    pars,ok=e.model()
    if not ok:
        raise ValueError('unvalidated envelope')
    snr=w.p_flux/w.p_wide/w.p_noise
    margin=np.log(w.p_wide/e.envelope(snr,pars))
    miss=(margin>=0.)!=w.resolved
    if miss.mean()>.01 or not np.isfinite(margin).all():
        raise ValueError('envelope transfer')
    return w.assign(snr=snr,margin=margin,disagreement=miss)


def audit(w):
    tab=[]
    for meta,k in a.strata(w):
        v=w[k]
        bad=v.disagreement
        q=v.amp2
        tab.append(dict(**meta,n=len(v),errors=bad.sum(),max_discrepancy=abs(v.margin[bad]).max(),
          min_margin=v.margin.min(),max_margin=v.margin.max(),median_snr=v.snr.median(),
          median=q.median(),upper=q.quantile(.95),maximum=q.max(),avg=q.mean(),
          trace=v.trace2.mean(),negative_minor=(q>v.trace2).mean(),
          correlation=np.corrcoef(q,v.margin)[0,1],trace_correlation=np.corrcoef(q,v.trace2)[0,1]))
    return tab


def footprint(w,area):
    ok,on=b.sky(w,area)
    if area=='spt':
        off=w.spt_sync_off.values
    elif area=='at20':
        off=w.shift_average.values
    else:
        off=w.act_site_off.values
    if not np.isin(on[ok],[0.,1.]).all() or not np.all((off[ok]>=0.)&(off[ok]<=1.)):
        raise ValueError('event')
    return ok,100.*np.column_stack([on-off,on,off])


def choose(w,band,flag,case):
    ok=(w.resolved.values==flag)&((w.Am.values>=-.5)==(band=='flat'))
    if case in ['S','M']:
        ok&=w.code.values==int(case=='M')
    if case in ['high_snr','low_snr']:
        ok&=(w.snr.values>=200.)==(case=='high_snr')
    if case=='trim':
        ok&=(w.amp2.values<.12)&(abs(w.margin.values)<.08)
    if case=='away':
        ok&=abs(w.margin.values)>=.005
    if case=='no_at20':
        ok&=~w.at20.values
    if case=='measured':
        ok&=(w.p_axis.values>0.)&(abs(w.major_calc-w.p_axis).values<.1)
    return ok


def design(w,case):
    if case not in CASES:
        raise ValueError('unknown specification')
    f=np.log(w.F.values)
    A=w.Am.values
    D=w.D.values
    area=w.margin.values.copy()
    chi=w.amp2.values.copy()
    if case=='observed':
        chi=abs(w.raw2.values)
    if case=='ratio':
        area=np.log(w.p_wide.values)
    if case=='trace':
        area=w.trace2.values
    if case=='clip':
        chi=chi.clip(max=.12)
    if case=='uncontrolled':
        return np.zeros(len(w),int),chi[:,None]/.02
    key=b.cells(w,'location' if case=='sky' else 'main')
    extra=[]
    if case not in ['flux_cells','add_area','additive']:
        width={'fine':.0125,'coarse':.05}.get(case,.025)
        extra.append(np.floor(area/width))
    if case=='change':
        extra.append(np.searchsorted([-.08,-.03,.03,.08],D))
    if case=='local':
        extra.append(w.p_field.values)
    if extra:
        key=np.unique(np.column_stack([key,*extra]),axis=0,return_inverse=True)[1]
    x=[chi/.02]
    if case!='flux_cells':
        x.append(area)
    if case not in ['flux_cells','add_area']:
        x.extend([f,A,D,abs(D),np.log(w.p_noise),np.log(w.p_beam1),np.log(w.p_beam2),w.p_radius])
    if case in ['first','both']:
        x.extend([np.log(w.wide),w.amp1])
    if case in ['mid','both']:
        x.append(np.log(w.mid_wide))
    if case=='snr':
        v=np.log(w.snr.values/200.)
        x.extend([v,v*v])
    if case=='beam':
        x.extend([w.beam.values.real,w.beam.values.imag,w.mark2])
    if case=='angle':
        x.extend([w['align'],w.mark1,w.mark2])
    return key,np.column_stack(x)


def evaluate(out,w,y,meta):
    case=meta['case']
    primary=meta['area']=='act' and meta['flag']==1 and case=='main'
    full=case=='main'
    code,x=design(w,case)
    target=dict(**meta,n=len(w),events=int(np.rint(y[:,1].sum()/100.)),control=y[:,2].sum()/100.)
    stats={}
    solved=[]
    try:
        model=p.fit(code,x,y)
        q=model.weight
        stats=dict(**model.diag,max_x=x[:,0].max(),min_x=x[:,0].min(),max_chi=w.amp2.max(),
                   min_chi=w.amp2.min(),conditioned_width=q@w.margin,partial_mid=q@np.log(w.mid_wide),
                   partial_first=q@np.log(w.wide),partial_snr=q@np.log(w.snr))
        for label,width,phase,region in b.r.blocks(w):
            ids,count,deleted,err,low,high,cond=model.blocks(region)
            solved.append((dict(axis=label,width=width,phase=phase,regions=len(ids)),ids,count,
                          deleted,err,low,high,cond))
    except p.Unsupported as error:
        if primary:
            raise
        out['support'].append({**target,**stats,'status':str(error)})
        return
    out['support'].append({**target,**stats,'status':'ok'})
    if primary:
        k=np.argsort(-abs(q),kind='stable')[:20]
        for j in k:
            out['influence'].append(dict(**meta,id=w.r1.values[j],effect_weight=q[j],
                    fraction=q[j]**2/(q@q),amp=w.amp2.values[j],margin=w.margin.values[j],
                    event=y[j,1]*.01,off=y[j,2]*.01,code=w.code.values[j]))
    estimates=[]
    for lab,ids,count,h,err,low,high,cond in solved:
        np.testing.assert_allclose(h[:,0],h[:,1]-h[:,2],atol=1.e-7)
        estimates.append([err,low,high,h.min(axis=0),h.max(axis=0)])
        if full:
            out['grid'].append(dict(**meta,**lab,value=model.value[0],se=err[0],
                              low=low[0],high=high[0],worst_condition=cond.max()))
        if primary:
            for j,key in enumerate(ids):
                out['delete'].append(dict(**meta,**lab,group=key,lost=count[j],condition=cond[j],
                                  **dict(zip(TESTS,h[j],strict=True))))
    records=np.array(estimates)
    for k,key in enumerate(TESTS):
        out['main'].append(dict(**target,term=key,primary=int(primary and k==0),used=stats['used'],
            effective=stats['effective'],value=model.value[k],low=records[:,1,k].min(),
            high=records[:,2,k].max(),se=records[:,0,k].max(),
            min_delete=records[:,3,k].min(),max_delete=records[:,4,k].max()))


def run():
    w=collect()
    out={k:[] for k in ['support','main','grid','delete','influence']}
    out['audit']=audit(w)
    print('flag errors',w.disagreement.sum(),len(w),flush=True)
    for area in b.AREAS:
        ok,y=footprint(w,area)
        for band in b.BANDS:
            for flag in [1,0]:
                cases=CASES if area=='act' and flag==1 else ['main','uncontrolled','flux_cells','additive']
                for case in cases:
                    use=ok&choose(w,band,flag,case)
                    meta=dict(area=area,band=band,flag=flag,case=case)
                    evaluate(out,w[use],y[use],meta)
    tab=pd.DataFrame(out['main'])
    if tab.primary.sum()!=2:
        raise ArithmeticError('primary family')
    for key,rows in out.items():
        write(key,rows)
    show=tab[(tab.term=='excess')&(tab.flag==1)&(tab.case=='main')]
    print(show[['area','band','n','used','effective','value','low','high']].round(4).to_string(index=False))
    print('unsupported',[(r['area'],r['case'],r['band'],r['status'])
                          for r in out['support'] if r['status']!='ok'])


if __name__=='__main__':
    run()
