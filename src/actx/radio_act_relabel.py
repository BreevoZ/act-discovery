"""Z82. Label migration and change to earlier ACT contrasts at fixed membership."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_act_phase as m

b=m.b
q,f,s,d=b.q,b.f,b.s,b.d
NAMES={'mask':['S_gap'],'sky':['pair_Y_1','pair_T_1']}


def check(meta,mode,term,fit,expected):
    """Verify the raw slopes and deletion errors against the published local tables."""
    if mode=='binary' and meta['band']=='faint':
        return
    z=expected[mode]
    if mode=='continuous':
        if term=='pair_T_1':
            return
        z=z[z.band==meta['band']]
    z=z[(z.area==meta['area'])&(z.task==meta['task'])&(z.term==term)&(z.case=='main')]
    if len(z)!=1 or z.n.iloc[0]!=meta['n']:
        raise ArithmeticError('previous sample')
    np.testing.assert_allclose(fit,[z.value.iloc[0],z.se.iloc[0]],atol=1.e-10,rtol=0.)


def membership(v,alpha,odd,case):
    corrected=b.adjust(alpha,odd,case)
    before=alpha>=-.5
    after=corrected>=-.5
    w=(v.strata.astype(int)*2+after)
    counts=np.bincount(w,minlength=2*(int(v.strata.max())+1)).reshape(-1,2)
    used=(counts.min(axis=1)>0)
    stat=dict(flat=after.sum(),lost=(before&~after).sum(),added=(~before&after).sum(),
        shared=used.sum(),supported=counts[used].sum(),mean_change=(corrected-alpha).mean(),
        rms_change=np.sqrt(np.mean((corrected-alpha)**2)))
    return corrected,after,stat


def change(z,raw,area,band,task,expected,out):
    v=f.rows(z,raw,band,'main',task)
    x,even=b.phase(z,v.index)
    names=NAMES[task]
    y=np.column_stack([v.y[:,v.names.index(k)] for k in names])
    alpha=v.y[:,v.names.index('alpha')]
    key=dict(area=area,band=band,task=task,n=len(alpha))
    for case in b.G:
        a,flat,counts=membership(v,alpha,x,case)
        out['labels'].append(dict(**key,case=case,**counts))
    for mode in ['binary','continuous']:
        for step in b.GRID:
            region=s.region(v.ra,*step)
            base={}
            for case in b.G:
                if case not in ['raw','south','overlap'] and step!=b.GRID[0]:
                    continue
                score=b.adjust(alpha,x,case)
                design=((score>=-.5)[:,None].astype(float) if mode=='binary' else
                        np.column_stack([np.clip(score,-1.6,.6)/.5,v.x[:,1]]))
                h=q.regression(design,y,v.strata,region)
                if case=='raw':
                    base=h
                df=len(h.parent)-1
                info=dict(**key,case=case,mode=mode,width=step[0],offset=step[1],regions=df+1)
                for j,k in enumerate(names):
                    if case=='raw' and step==b.GRID[0]:
                        check(key,mode,k,[h.value[j],h.se[j]],expected)
                    err=(h.delete[:,j]-base.delete[:,j]).std()*np.sqrt(df)
                    theta=h.value[j]-base.value[j]
                    w=t.isf(.025,df)
                    out['change'].append(dict(**info,term=k,value=h.value[j],se=h.se[j],
                          delta=theta,delta_se=err,low=theta-w*err,high=theta+w*err))


def conditional(out,v):
    for area in ['all',*d.AREAS]:
        u=v if area=='all' else v[v.area==area]
        for band in ['all',*b.BANDS]:
            z=u if band=='all' else u[u.band==band]
            ra=z.ra.values
            # Distinct cells in the two ACT strips. Six original and three fainter bins.
            edges=np.r_[f.EDGES[:-1],s.EDGES]
            strata=(s.region(ra)*100+(z.area=='north').values*10
                   +np.searchsorted(edges,z.flux,side='right')-1)
            names=['site','failed','nearby','off','clearance']
            response=z[names].values
            for case in m.CASES:
                alpha=None if case=='flux' else b.adjust(z.alpha.values,z.odd.values,case)
                x=m.features(z.flux.values,alpha)
                design=np.column_stack([z.odd,z.even,x[:,1:]])
                for step in b.GRID if area=='all' and band=='all' else b.GRID[:1]:
                    h=q.regression(design,response,strata,s.region(ra,*step))
                    np.testing.assert_allclose(h.value[4],h.value[3]-h.value[1],atol=1.e-9)
                    df=len(h.parent)-1
                    for j,k in enumerate(names):
                        val=h.value[j]
                        se=h.se[j]
                        half=t.isf(.025,df)*se
                        out['conditional'].append(dict(area=area,band=band,case=case,n=len(z),
                              width=step[0],offset=step[1],term=k,value=val,se=se,
                              low=val-half,high=val+half,regions=df+1))


def run():
    out={k:[] for k in ['labels','change','conditional']}
    expected={k:pd.read_csv(d.o.ROOT/'results'/('radio_'+name+'_test.csv'))
          for k,name in [('continuous','fainter'),('binary','spectrum')]}
    for area in d.AREAS:
        z,raw=d.collect(area)
        for band in b.BANDS:
            for task in NAMES:
                change(z,raw,area,band,task,expected,out)
    v=b.mask()
    conditional(out,v)
    for name,t0 in out.items():
        b.write(name,t0)
    print(pd.DataFrame(out['labels']).query("case=='south'").to_string(index=False))
    tab=pd.DataFrame(out['conditional'])
    print(tab[(tab.area=='all')&(tab.band=='all')&(tab.width==6)&
            tab.term.isin(b.TASKS)].to_string(index=False))


if __name__=='__main__':
    run()
