"""Primary transfer tests in two populations disjoint from the ACT + DESI training cells."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .external_maps import inputs,cells
from .external_stats import Experiment,terms,attenuate,forecast,learn,test_sample,signed,holm,OUT
from .edge_analysis import fields


def spectroscopic(exp,blocks):
    a=exp.parent.copy()
    a['shared']=np.isin(cells(a),blocks)
    a['eligible']=a.selected&np.isfinite(a.ref)&((a.spec==1)|(a.z>.70))
    a['external']=a.eligible&~a.shared
    a['train']=a.id.isin(exp.a[exp.keep].id)
    assert not (a.external&a.train).any()
    assert a.train.sum()==exp.keep.sum()
    edges=signed(a,exp.p)
    np.testing.assert_allclose(edges[exp.index],exp.edge)
    return a,edges


def comparisons(exp):
    coef,means,blocks=learn(exp)
    a,g=inputs()
    d,h=spectroscopic(exp,blocks)
    assert not np.isin(cells(a[a.external]),blocks).any()
    assert not a.id[a.external].isin(d.id[d.external]).any()
    measures=fields(g)
    rows=[]
    atten=[]
    primary=[]
    for name in ['y','k','x','q']:
        if name in measures:
            y,k=measures[name]
            stats=test_sample(a,y,k&a.external.values)
        else:
            stats=test_sample(d,h[:,int(name=='q')],d.external.values)
        assert not np.isin(stats.blocks,blocks).any()
        group=dict(field=name,n=stats.N,blocks=stats.G,strata=len(stats.strata))
        out=terms(stats,coef)
        rows.extend({**group,**z} for z in out)
        if name in measures:
            z=out[0]
            signed_p=z['p'] if z['value']>0. else 1.
            p_joint=2*t.sf(abs(z['value']/z['joint_se']),min(len(blocks),stats.G)-1)
            primary.append({**group,'test':'positive','effect':z['value'],'se':z['se'],
                            'p':signed_p,'joint_p':p_joint if z['value']>0. else 1.})
        else:
            for fraction in [1.,.5]:
                w=attenuate(stats,coef,1. if name=='x' else -1.,fraction)
                atten.append({**group,**w})
                if fraction==1.:
                    label='plus' if w['plus_value']<=w['minus_value'] else 'minus'
                    primary.append({**group,'test':'attenuation','effect':w[label+'_value'],
                                    'se':w[label+'_se'],'p':w['p'],'joint_p':w['joint_p']})
    f=forecast(a,measures['y'][0],a.external.values,coef[0],means)
    p=pd.DataFrame(primary)
    p['holm_4']=holm(p.p)
    p['joint_holm_4']=holm(p.joint_p)
    r=pd.DataFrame(rows)
    take=r.model.isin(['both','free','M','N'])
    print(p.to_string(index=False))
    print(r[take][['field','model','value','se','joint_se','slope','M_value','M_se','N_value','N_se']].round(7).to_string(index=False))
    print(pd.DataFrame(f).round(7).to_string(index=False))
    for name,obj in [('primary',p),('associations',r),('attenuation',atten),('forecast',f)]:
        pd.DataFrame(obj).to_csv(OUT/('external_'+name+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    comparisons(Experiment(store=True))

