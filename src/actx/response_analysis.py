"""T. Are two separated-redshift edge constraints compatible with ACT prediction?"""
import numpy as np
import pandas as pd
from .response_rank import test_rank
from .response_stats import Groups,validation,summarize,moments,model_geometry,fits
from .initial_pairs import inputs
from .pivotal import masks
from .pivotal_analysis import diff,OUT,holm,PATH
from .published import revised
from .initial_analysis import count,radius
from .measure import sky_blocks,held_out
from .edge_maps import read
from .edge_analysis import fields

OPTICAL=['logM','logN','logR','bcg']
ORDER=['Y','x','q']


def signed(a,p,key='separated',scheme='data',hx=.20,hq=.10,**kw):
    use=masks(a,p)[key] if isinstance(key,str) else key
    x=diff(count(p,a.r500.values,use,scheme=scheme,h=hx,**kw))
    q=diff(count(p,radius(a,2./3.),use,scheme=scheme,h=hq,**kw))
    return np.column_stack([x,q])


class Experiment:
    def __init__(self,store=False):
        # Largest r500 in full parent table is below 1.55 Mpc.
        b,p=inputs(0.,2.2)
        a=revised(b)
        k,g=read(a)
        self.maps=g
        self.fields=fields(g)
        self.a=a.iloc[k].reset_index(drop=True)
        self.keep=(self.a.selected&np.isfinite(self.a.ref)).values
        self.edge=signed(a,p)[k]
        with np.load(PATH) as z:
            np.testing.assert_equal(z['ids'],a.id.values)
            np.testing.assert_allclose(self.edge[:,0],diff(z['separated'][k]),atol=1.e-10)
        if store:
            self.parent=a
            self.p=p
            self.index=k

    def alternate(self,*args,**kw):
        return signed(self.parent,self.p,*args,**kw)[self.index]

    def groups(self,field='y',d=3,edge=None,subset=None,width=6.,offset=0.,stratum=None):
        y,k=self.fields[field] if isinstance(field,str) else field
        u=self.keep&k
        if subset is not None:
            u&=np.asarray(subset)
        a=self.a[u]
        if edge is None:
            edge=self.edge
        z=np.clip(np.floor(a.z.values*10+1.e-8),4,10).astype(int)
        if stratum is None:
            h=z*100+a.source.values*10+a.spec.values
        else:
            h=np.asarray(stratum)[u]
        j=sky_blocks(a.ra.values,a.dec.values,width,offset)
        v=np.column_stack([a[OPTICAL[:d]].values,y[u],edge[u]])
        return Groups(v,j,h)


def rank_table(stat,full=True):
    m=stat.cov[:-3,-3:]
    s=stat.scores[:,:-3,-3:]
    subsets=([('full',[0,1,2]),('xq',[1,2]),('Yx',[0,1]),('Yq',[0,2]),
              ('x',[1]),('q',[2]),('Y',[0])] if full else [('full',[0,1,2])])
    rows=[]
    for name,cols in subsets:
        v=test_rank(m[:,cols],s[:,:,cols])
        rows.append(dict(columns=name,**v))
    return rows


def moment_table(stats):
    rows=[]
    n=stats.G
    names=OPTICAL[:len(stats.cov)-3]+ORDER
    for i,x in enumerate(names):
        for j,y in enumerate(names):
            if j<i:
                continue
            scores=stats.scores[:,i,j]
            se=np.sqrt(n/(n-1)*(scores@scores))
            v=stats.cov[i,j]
            shares=scores**2/(scores@scores)
            r=v/np.sqrt(stats.cov[i,i]*stats.cov[j,j])
            rows.append(dict(first=x,second=y,moment=v,se=se,t=v/se,correlation=r,
                             max_var=shares.max(),effective=1./(shares@shares)))
    return rows


def report(stats,validation_set=True,full=True):
    s=stats.series()
    np.testing.assert_allclose(s.cov[0],stats.cov,atol=1.e-10)
    models=fits(s.cov)
    v={k:moments(b,s.cov) for k,b in models.items()}
    rows=[]
    names=list(v) if full else ['free','both']
    for k in names:
        rows.append(dict(fit='apparent',model=k,**summarize(v[k],v['free'],models[k])))
    if validation_set:
        fold=held_out(stats.blocks)
        values,coefs,both=validation(stats,fold)
        for k in names:
            rows.append(dict(fit='transfer',model=k,**summarize(both[k],both['free'])))
            if full:
                for i in [0,1]:
                    rows.append(dict(fit='test'+str(i),model=k,
                                **summarize(values[i][k],values[i]['free'],coefs[i][k])))
    return rows


def outputs(exp):
    rows,rank,raw,sets=[],[],[],[]
    for field in ['y','k']:
        for d in [3,4]:
            t=exp.groups(field,d)
            s=t.series()
            desc=dict(field=field,d=d,n=t.N,blocks=t.G,strata=len(t.strata))
            print(desc,flush=True)
            sets.append(dict(**desc,**model_geometry(s)))
            raw.extend({**desc,**v} for v in moment_table(t))
            rank.extend({**desc,**v} for v in rank_table(t))
            rows.extend({**desc,**v} for v in report(t))
    r=pd.DataFrame(rank)
    k=r['columns']=='full'
    r.loc[k,'holm_4']=holm(r.loc[k,'p'])
    print(r[['field','d','columns','q_low','gap','p','p_strong','holm_4']].round(7).to_string(index=False))
    f=pd.DataFrame(rows)
    x=f[f.model.isin(['M','free','both'])&f.fit.isin(['transfer','apparent'])]
    cols=['field','d','fit','model','risk_fraction','risk_fraction_se','fraction','fraction_lo','fraction_hi',
          'x','x_se','q','q_se']
    print(x[cols].round(6).to_string(index=False))
    for name,obj in [('fits',f),('rank',r),('moments',pd.DataFrame(raw)),('geometry',pd.DataFrame(sets))]:
        obj.to_csv(OUT/('response_'+name+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    outputs(Experiment())

