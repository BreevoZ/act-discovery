"""Z8c. Change optical and convergence positions separately in the conditional projection."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_projection_stats as z, cmass_moments as m
from .compact import write_csv
from .inference import holm

OUT=z.OUT
VIEWS=['paired','center','control']
SCIENCE={'act':['mv_low','pol_low'],'external':['mv_low']}


def project(part,foot,variant,field,optical,lensing):
    u=m.matrix(foot,field,variant,optical)
    cols=u.shape[1]
    r=np.zeros((u.shape[0]+1,cols+1))
    r[:-1,:-2]=u[:,:-1]
    r[-1,-2]=1.
    r[:-1,-1]=m.matrix(foot,field,variant,lensing)[:,-1]
    return r.T@part['scatter']@r


def contrasts(estimates):
    e=estimates['paired','paired']
    comparisons=[
        ('replace_counts',('center','paired'),('paired','paired')),
        ('replace_both',('center','center'),('paired','paired')),
        ('offset_change',('center','control'),('paired','control')),
        ('counts_at_center',('center','center'),('paired','center'))]
    def values(key):
        def v(index):
            return getattr(estimates[index],key)
        for i in VIEWS:
            np.testing.assert_allclose(v((i,'paired')),v((i,'center'))-v((i,'control')),
                                       atol=2.e-12,rtol=1.e-10)
        return np.concatenate([v(a)-v(b) for _,a,b in comparisons],axis=-1)
    return m.Estimate(e.block,e.trained,e.tested,[k for k,_,_ in comparisons],
                      *(values(k) for k in ('value','score','deleted')))


def analyze(galaxies):
    rows=[]
    changes=[]
    check=[]
    for (foot,tag),part in galaxies.items():
        b=part['block']
        n=part['sizes'][:,0]
        channels=SCIENCE[foot]+(['diff_low','curl_low'] if foot=='act' else ['mv_mf','pp_low'])
        for variant in ['main','outer']:
            for field in channels:
                est={}
                keys=dict(footprint=foot,tag=tag,variant=variant,field=field,n=n.sum())
                for optical in VIEWS:
                    for lensing in VIEWS:
                        t=project(part,foot,variant,field,optical,lensing)
                        d=z.stats(b,n,t)
                        e=d.subset(['parallel'])
                        est[optical,lensing]=e
                        k=dict(**keys,optical=optical,lensing=lensing)
                        primary=(optical=='center' and lensing=='center' and field in SCIENCE[foot])
                        geo=primary and variant=='main'
                        for row in m.describe(e,k,geo=geo):
                            rows.append(dict(**row,mark_fraction=d.value[-1]))
                        if primary:
                            check.extend(dict(**k,**row) for row in z.crossfit(b,n,t))
                changes.extend(m.describe(contrasts(est),keys))
    a=pd.DataFrame(rows)
    truth=pd.read_csv(OUT/'cmass_projection_values.csv')
    prior=truth[(truth.width==6)&(truth['case'].isin(['main','control','center']))&(truth.quantity=='parallel')]
    original=a[(a.optical=='paired')&(a.field=='mv_low')&(a.variant=='main')]
    d=original.assign(case=original.lensing.replace({'paired':'main'})).merge(
        prior,on=['footprint','tag','case'],validate='one_to_one')
    if len(d)!=18:
        raise ValueError('prior alignment')
    np.testing.assert_allclose(d.value_x,d.value_y,atol=1.e-12)
    np.testing.assert_allclose(d.se_x,d.se_y,atol=1.e-12)
    for status in ['center','control']:
        ok=((a.width==6)&(a.optical=='center')&(a.lensing==status)&(a.variant=='main')&
            (a.tag!='lrg_overlap')&a.field.isin(['mv_low','pol_low']))
        if ok.sum()!=6:
            raise ValueError('center-only comparison family')
        p=(student.sf(a.t[ok],a.df[ok]) if status=='center' else a.p[ok].values)
        a.loc[ok,'family']=status
        a.loc[ok,'test_p']=p
        a.loc[ok,'holm']=holm(p)
    return a,pd.DataFrame(changes),pd.DataFrame(check)


def main():
    _,gal=z.cp.run()
    a,d,c=analyze(gal)
    for name,table in [('positions',a),('compare',d),('refits',c)]:
        write_csv(OUT/('cmass_sky_'+name+'.csv'),table)
    print(a[a.family.notna()][['footprint','tag','field','family','value','se','t','holm']].to_string(index=False))


if __name__=='__main__':
    main()
