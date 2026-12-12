"""V2b discrete balancing of recorded optical levels in matched pairs."""
import numpy as np
import pandas as pd
from .balance_analysis import ORDER,OUT,evaluate,CENTRAL
from .matched_analysis import frame,basic
from .matched_literal import direct_pairs
from .matched_maps import load,COHORTS
from .measure import sky_blocks
from .circulation import Circulation

FIELDS=['logM','bcg','z','zW1','zmag','w1mag','logR','S','richness','cib4_core','y4_core',
        'baseline_long_beam','polonly_long_beam','tonly_long_beam','curl_long_beam','tsznull_core',
        'diff_f150_f090_long_beam','baseline_small_beam','cib4_long_beam','cib4_small_beam']


def levels(a,key):
    z=np.rint(a.z.values*10000).astype(int)
    source=a.source.values
    for tag,extra in [('all',[]),('count',[a.Ngal.values]),('count_source',[a.Ngal.values,source]),
                      ('count_source_z',[a.Ngal.values,source,z//1000]),
                      ('count_source_fine',[a.Ngal.values,source,z//200])]:
        idx=pd.MultiIndex.from_arrays([a[key].values]+extra).factorize(sort=False)[0]
        yield tag,idx


def main():
    rows=[]
    weights=[]
    effects=[]
    check=[]
    for name in COHORTS:
        t,g=load(name)
        keep=basic(t)
        a=t[keep].reset_index(drop=True)
        y=frame(t,g)[FIELDS][keep].reset_index(drop=True)
        b=sky_blocks(a.ra.values,a.dec.values)
        identities={}
        for order in ORDER:
            control='logM' if order=='bcg' else 'bcg'
            i,j,w=direct_pairs(a.assign(mass=a[order].values))
            for tag,level in levels(a,control):
                key=dict(cohort=name,version=tag,ordering=order)
                d=Circulation(b,level,i,j,w,a.z.values)
                np.testing.assert_array_equal(b[i],b[j])
                fit=d.evaluate(y)
                if tag not in identities:
                    identities[tag]=[]
                identities[tag].append(fit)
                weights.append(dict(**key,**d.meta,control=control,order_delta=d.net@a[order].values))
                effects.extend(dict(**key,field=f,value=v,se=s) for f,v,s in zip(y.columns,fit.mean,fit.se))
                print(name,order,tag,d.meta['forced_pairs'],round(d.meta['max_ratio'],2),
                      d.meta['tv'],flush=True)
                if name=='main' and tag in ['all','count_source_z']:
                    idx=[fit.names.index(k) for k in CENTRAL]
                    # The cells with largest weight and largest standardized score.
                    val=y[CENTRAL].values
                    ids=[np.argmax(fit.totals),np.argmax(abs(fit.scores[:,idx]/fit.se[idx]).max(axis=1))]
                    delta=1.e-3
                    for p in np.unique(ids):
                        slope=(d.refit(val,p,delta)-d.refit(val,p,-delta))/(2*delta)
                        for k,h in enumerate(idx):
                            expected=fit.scores[p,h]
                            err=abs(slope[k]-expected)/fit.se[h]
                            check.append(dict(**key,cell=fit.block[p],field=fit.names[h],finite=slope[k],
                                              exact=expected,absolute_SE_error=err))
                            assert err<5.e-6
                del d
        for tag,fits in identities.items():
            v,c=evaluate(fits)
            rows.append(dict(cohort=name,version=tag,**v))
            print(name,tag,'Q',round(v['rank'],3),flush=True)
    for name,data in [('summary',rows),('support',weights),('fields',effects),('refits',check)]:
        pd.DataFrame(data).to_csv(OUT/('circulation_'+name+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    main()
