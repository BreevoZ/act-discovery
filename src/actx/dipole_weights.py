"""Z4c. Signed changes in local observables at fixed/reweighted DESI selections."""
from itertools import permutations
from math import factorial
from time import monotonic
import numpy as np
import pandas as pd
from . import dipole_marks as dm, dipole_regions as r, dipole_mass as m
from .compact import write_csv
from .inference import holm

OUT=r.g.OUT
DIPOLE=['B','H_power','T','dG_T','dG_dH','Y','B_ctrl','H_power_ctrl']
KAPPA=m.PRIMARY+['mv_main','mv_long','B','T','mv_low_ctrl','pol_low_ctrl']
TEST={'full':['B','H_power'],'lens':['mv_low','pol_low','curl_low']}


def allocation(names=dm.FACTORS):
    """Linear contrasts of the 16 normalized subset means, averaged over 24 orders."""
    rows=dm.SUBSETS+dm.CONDITIONS
    cols=['original','catalog','change']+['add_'+k for k in names]+dm.CONDITIONS
    c=pd.DataFrame(0.,index=rows,columns=cols)
    c.loc['unit','original']=1.
    c.loc[dm.FULL,'catalog']=1.
    c.loc[dm.FULL,'change']=1.
    c.loc['unit','change']=-1.
    for key in dm.CONDITIONS:
        c.loc[key,key]=1.
        c.loc['unit',key]=-1.
    for order in permutations(names):
        prior='unit'
        for i,k in enumerate(order):
            current=''.join(v for v in names if v in order[:i+1])
            c.loc[current,'add_'+k]+=1./factorial(len(names))
            c.loc[prior,'add_'+k]-=1./factorial(len(names))
            prior=current
    np.testing.assert_allclose(c[['add_'+k for k in names]].sum(axis=1),c.change,atol=2.e-15)
    return c


def raw_values(z,w):
    def h(k):
        return z[:,:,r.g.LABELS.index(k)].astype('c16')
    G,H,T=h('gT'),h('B'),h('T')
    dg=h('gB')-G
    def dot(x,y):
        return -(x.conj()*y).real
    data=dict(B=dot(G,H),H_power=abs(H)**2,T=dot(G,T),dG_T=dot(dg,T),
              dG_dH=dot(dg,H-T),Y=dot(G,h('Y')))
    return {k:r.pair(w,v) for k,v in data.items()} | {
                k+'_ctrl':r.pair(-w[:,1:],data[k][:,1:]) for k in ['B','H_power']}


def full():
    a=dm.enrich(r.centers())
    scale=a[a.tracer<2].groupby(['tracer','north','ntile']).R.agg(['size','min','max']).reset_index()
    if (scale['max']-scale['min']).max()>1.e-8:
        raise ValueError('nonconstant scaling at fixed cap and tile count')
    write_csv(OUT/'dipole_ntile.csv',scale)
    rows=[]
    start=monotonic()
    for j,(b,d) in enumerate(a.groupby('block')):
        z=r.chart(b,d)
        w=r.weights(r.eligible(d))
        rows.extend(dm.reduce(d,w,raw_values(z,w)))
        if (j+1)%50==0:
            print('mark cells',j+1,round(monotonic()-start,1),flush=True)
    return pd.DataFrame(rows)


def scores(d,fields,design):
    n=d[d.scheme=='unit'].set_index('block').sort_index()
    if n.index.has_duplicates or len(n)*len(design)!=len(d):
        raise ValueError('incomplete regional contrast')
    v=[]
    s=[]
    j=[]
    for key in design.index:
        f=d[d.scheme==key].set_index('block').sort_index()
        np.testing.assert_array_equal(f.index,n.index)
        np.testing.assert_array_equal(f.n.values,n.n.values)
        a,b,c=r.location(f[fields].values,f.exposure)
        v.append(a)
        s.append(b)
        j.append(c)
    return (n.index.to_numpy(),int(n.n.sum()),
            design.values.T@np.stack(v),
            np.einsum('sk,sij->kij',design.values,np.stack(s)),
            np.einsum('sk,sij->kij',design.values,np.stack(j)))


def estimates(rows,sample,fields):
    c=allocation()
    estimates=[]
    influences=[]
    for (tag,part),d in rows.groupby(['survey','part']):
        if d.block.nunique()<3:
            continue
        blocks,n,y,h,deleted=scores(d,fields,c)
        for t,name in enumerate(c.columns):
            sel=d[d.scheme==name] if name in dm.CONDITIONS else None
            key=dict(footprint=sample,survey=tag,part=part,n=n,contrast=name)
            if sel is not None:
                key.update(strata=int(sel.strata.sum()),variable=int(sel.variable.sum()))
            geo=(part=='all' and name in ('change','exact'))
            estimates.extend(r.measure(key,fields,y[t],h[t],blocks,deleted[t],geo))
            if part=='all' and name in ['exact','change']:
                for k in TEST[sample]:
                    i=fields.index(k)
                    influences.append(pd.DataFrame(dict(footprint=sample,survey=tag,field=k,contrast=name,
                                                       block=blocks,score=h[t,:,i],value=y[t,i])))
    return pd.DataFrame(estimates),pd.concat(influences,ignore_index=True)


def check(data):
    base=pd.read_csv(OUT/'dipole_diagnostics.csv')
    base=base[(base.width==6)&(base.field=='B')]
    for tag in ['elg','lrg']:
        for ver,meth in [('all','original'),('weight','catalog')]:
            x=base[(base.survey==tag)&(base.part==ver)].iloc[0]
            y=data[(data.survey==tag)&(data.part=='all')&(data.field=='B')&
                   (data.footprint=='full')&(data.contrast==meth)&(data.width==6)].iloc[0]
            np.testing.assert_allclose([x.n,x.value,x.se],[y.n,y.value,y.se],rtol=1.e-10)


def main():
    _,lens=m.collect()
    data=[];scores=[]
    for rows,name,fields in [(lens,'lens',KAPPA),(full(),'full',DIPOLE)]:
        df,h=estimates(rows,name,fields)
        data.append(df)
        scores.append(h)
    table=pd.concat(data,ignore_index=True)
    check(table)
    sel=((table.width==6)&(table.part=='all')&(table.contrast=='exact')&
         (((table.footprint=='full')&table.field.isin(TEST['full']))|
          ((table.footprint=='lens')&table.field.isin(TEST['lens']))))
    if sel.sum()!=10 or table.p[sel].isna().any():
        raise ValueError('unexpected family')
    table.loc[sel,'holm']=holm(table.p[sel].values)
    print(table.loc[sel,['survey','n','field','strata','variable','value','se','t','holm']].to_string(index=False))
    write_csv(OUT/'dipole_weights.csv',table)
    write_csv(OUT/'dipole_influence.csv',pd.concat(scores,ignore_index=True))


if __name__=='__main__':
    main()
