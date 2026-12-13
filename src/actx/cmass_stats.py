"""Z8a. Train on one grid, validate on the other and apply at observed sky positions."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_moments as m, cmass_grid as cg
from .compact import write_csv
from .inference import holm

OUT=cg.OUT
P=m.PRIMARY
FOOT=cg.rl.FOOT
NULL=['curl_low','diff_low']
HIGH=['elg_high','lrg_high']


def setups(target):
    for variant in ['main','tight','plain','outer']:
        yield variant,variant,P,P,'paired'
    for view in ['center','control']:
        yield view,'main',P,P,view
    yield 'long','main','mv_long','mv_long','paired'
    alt=['tt_low','pol_low'] if target=='act' else ['tt_low','pp_low','mv_mf']
    for field in alt:
        yield 'validate_'+field,'main',P,field,'paired'
    for field in NULL:
        if target=='act':
            yield 'validate_'+field,'main',P,field,'paired'
        else:
            yield 'fit_'+field,'main',field,P,'paired'


def fit_rows(model,variant,foot,field):
    b=model.block
    h=model.scores
    cov=h.T@h*len(b)/(len(b)-1)
    for k,key in enumerate(m.basis(variant)):
        leave=model.refits[:,k]
        yield dict(footprint=foot,field=field,variant=variant,feature=key,n=model.n.sum(),
                   regions=len(b),condition=np.linalg.cond(model.scatter.sum(axis=0)[:-1,:-1]),
                   beta=model.beta[k],se=np.sqrt(cov[k,k]),delete_min=leave.min(),delete_max=leave.max(),
                   jack_se=leave.std(ddof=0)*np.sqrt(len(leave)-1))


def certificate(grids):
    validation=[]
    coeff=[]
    task={}
    for target in FOOT:
        source=m.OTHER[target]
        fits={}
        for case,variant,trainfield,testfield,view in setups(target):
            key=(variant,trainfield)
            if key not in fits:
                model=m.fit(grids[source],source,trainfield,variant)
                coeff.extend(fit_rows(model,variant,source,trainfield))
                fits[key]=model
            model=fits[key]
            b,n,a=m.grid_moments(grids[target],target,testfield,variant,view)
            out=m.validate(model,b,n,a)
            x=dict(footprint=target,case=case,training=source,fit=trainfield,field=testfield,
                   n=n.sum(),test_cells=len(b),train_cells=len(model.block),
                   shared_cells=(out.trained&out.tested).sum())
            validation.extend(m.describe(out,x,geo=case=='main'))
            task[target,case]=(variant,testfield,view,model)
    t=pd.DataFrame(validation)
    ok=(t.case=='main')&(t.quantity=='improvement')&(t.width==6)
    if ok.sum()!=2:
        raise ValueError('grid family')
    t.loc[ok,'holm']=holm(student.sf(t.t[ok],t.df[ok]))
    return t,pd.DataFrame(coeff),task


def applications(manifest,grids,task):
    values=[]
    scores=[]
    intervals=[]
    for target in FOOT:
        for tag in cg.TAGS:
            gal=cg.data(manifest,tag,target)
            for case,_,trainfield,_,_ in setups(target):
                variant,testfield,view,model=task[target,case]
                b,q,v=m.galaxy_moments(gal,grids[target],target,testfield,variant,view)
                e=m.apply(model,b,q)
                keys=dict(footprint=target,tag=tag,case=case,fit=trainfield,field=testfield,
                          n=q[:,0,0].sum(),active=v.sum(),cells=len(b))
                if case=='main':
                    intervals.append(dict(**keys,**m.ratio(e)))
                    for kind,table in [('score',e.score),('delete',e.deleted)]:
                        cols=[k for k in e.names if k.startswith('exact_')]
                        rows=pd.DataFrame(table,columns=e.names)[cols]
                        scores.append(rows.assign(block=e.block,footprint=target,tag=tag,
                                        trained=e.trained,tested=e.tested,kind=kind))
                if case in ['center','control','main','tight','outer','plain','long']:
                    terms=e.names
                elif case.startswith('fit_'):
                    terms=['exact_forecast']
                elif testfield in NULL or testfield=='mv_mf':
                    terms=['exact_observed']
                else:
                    terms=['exact_observed','exact_remaining']
                for row in m.describe(e.subset(terms),keys,geo=(case=='main')):
                    if row['width']==6 or row['quantity'].startswith('exact_'):
                        values.append(row)
    t=pd.DataFrame(values)
    sub=(t.width==6)&t.tag.isin(HIGH)
    primary=sub&(t.case=='main')&t.quantity.isin(['exact_forecast','exact_remaining'])
    null=sub&((t['fit'].isin(NULL)&(t.quantity=='exact_forecast'))|
              (t.field.isin(NULL)&(t.quantity=='exact_observed')))
    for ok,label in [(primary,'prediction'),(null,'null')]:
        if ok.sum()!=8 or not np.isfinite(t.t[ok]).all():
            raise ValueError('bad application family')
        p=student.sf(t.t[ok],t.df[ok]) if label=='prediction' else t.p[ok].values
        t.loc[ok,'family']=label
        t.loc[ok,'test_p']=p
        t.loc[ok,'holm']=holm(p)
    return t,pd.DataFrame(intervals),pd.concat(scores,ignore_index=True)


def main():
    manifest=cg.run()
    grids={k:cg.data(manifest,'grid',k) for k in FOOT}
    v,c,task=certificate(grids)
    write_csv(OUT/'cmass_grid_validation.csv',v)
    write_csv(OUT/'cmass_coefficients.csv',c)
    print(v[(v.width==6)&(v.case=='main')][['footprint','n','test_cells','quantity','value','se','t','holm']].to_string(index=False))
    if not (v.holm.dropna()<.05).all():
        print('WARNING: at least one validation did not meet prespecified criterion')
    t,r,s=applications(manifest,grids,task)
    for name,table in [('signals',t),('ratios',r),('regional',s)]:
        write_csv(OUT/('cmass_'+name+'.csv'),table)
    print(t[t.family.notna()][['footprint','tag','case','n','quantity','value','se','t','holm']].to_string(index=False))
    print(r[['footprint','tag','predicted','observed','ratio','kind','lo','hi']].to_string(index=False))


if __name__=='__main__':
    main()
