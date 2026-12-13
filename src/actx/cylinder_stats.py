"""Z26b. Shape slopes, geographic sensitivity and paired comparisons."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_sky as m
from .inference import group_sum,holm
from .compact import write_csv
from .square_local_stats import standard

a=m.a
EXTRA=['marginal']
FOCUS=m.PRIMARY+[('B',2.1),('T',2.1),('any3',3.),('matched3',3.),('unmatched3',3.)]


def extract(z,name):
    j=0 if name=='marginal' else m.CASES.index(name)
    p=z['d'][:,j]
    y=z['score'][:,j]
    if name=='marginal':
        # Undo the final three-column residualization using the normal equations.
        y=z['gram'][:,j]@(y/p[:,:,None])
        p=np.diagonal(z['gram'][:,j],axis1=1,axis2=2)
    return p,y,z['weight'][:,j]


def normalized(z,name,k):
    p,y,w=extract(z,name)
    ok=p[:,k]>0.
    if (np.any(ok!=(w>0.)) or np.any(y[~ok,k]!=0.) or ok.sum()<4):
        raise ValueError('empty versus informative areas')
    value,u,loo=a.scalar(p[:,k],y[:,k])
    rms,v,refit=standard(w[ok],p[ok,k],y[ok,k])
    vs=np.zeros_like(u)
    vs[ok]=v
    np.testing.assert_allclose(value*np.sqrt(p[:,k].sum()/w.sum()),rms,atol=1.e-10)
    return value,u,loo,rms,vs,p[:,k],y[:,k]


def geo(z,tag,j,k):
    n=z['n'][:,j]
    d=z['d'][:,j,k]
    t=z['gram'][:,j]
    net=z['white'][:,j,k]
    rank=z['rank'][:,j]
    q=n>0.
    return dict(survey=tag,model=m.CASES[j],term=m.TERMS[k],centers=n.sum(),
           areas=q.sum(),rank=rank.sum(),counts=z['nlevels'][:,j].sum(),min_df=(n-rank-3)[q].min(),
           cond=z['condition'][:,j].max(),weight=z['weight'][:,j].sum(),exposure=d.sum(),
           retained=d.sum()/t[:,k,k].sum(),rms=np.sqrt(d.sum()/z['weight'][:,j].sum()),
           area_eff=d.sum()**2/(d@d),peak=d.max()/d.sum(),
           max_row=z['peak'][:,j,k].max()**2/net.sum(),
           row_eff=net.sum()**2/z['fourth'][:,j,k].sum(),any3=z['hits'][:,j,0].sum(),
           matched=z['hits'][:,j,1].sum(),unique=z['clusters'] if j==0 else np.nan,
           incidences=z['incidences'] if j==0 else np.nan,max_hits=z['max_hits'] if j==0 else np.nan)


def stats(u,w):
    a0=group_sum(u,w)
    se=np.linalg.norm(a0,axis=0)
    return se*np.sqrt(len(a0)/(len(a0)-1.))


def pvalue(b,e,n):
    ok=e>1.e-14
    out=np.full_like(b,np.nan)
    out[ok]=2.*student.sf(abs(b[ok]/e[ok]),n-1)
    return out


def records(z,tag,name,k):
    value,u,loo,s,v,p,y=normalized(z,name,k)
    value0,u0,loo0,s0,v0,p0,y0=normalized(z,'main',k)
    ok=p>0.
    use=[m.OBS.index(a0) for a0 in m.PRIMARY]
    focus=[m.OBS.index(a0) for a0 in FOCUS]
    sharp=np.full(len(value),np.nan)
    if name=='main':
        sharp[use]=a.sign_p(y[ok][:,use])
    for width,offset in a.GEO if name=='main' else [a.GEO[0],(18.,0.)]:
        group=a.merge_blocks(z['block'],width,offset)
        h=group[ok]
        grouped=group_sum(u[ok],h)
        d=group_sum(p[ok],h)
        total=len(np.unique(group))
        n=len(d)
        errors=np.linalg.norm(grouped,axis=0)*np.sqrt(n/(n-1.))
        sd=stats(v[ok],h)
        paired=stats(u-u0,group)
        ds=stats(v-v0,group)
        if (errors[:len(a.OBS)]<=0.).any() or n<4:
            raise ArithmeticError('degenerate sky outcome')
        test=pvalue(value,errors,n)
        delta=pvalue(value-value0,paired,total)
        for i in range(len(m.OBS)) if width==6 else focus:
            field,radius=m.OBS[i]
            yield dict(survey=tag,model=name,term=m.TERMS[k],width=width,offset=offset,groups=n,
                    field=field,radius=radius,value=value[i],se=errors[i],p=test[i],std=s[i],
                    std_se=sd[i],sign=sharp[i] if width==6 else np.nan,
                    peak=d.max()/d.sum(),max_influence=(abs(grouped[:,i]).max()/errors[i]
                     if errors[i]>1.e-14 else np.nan),loo_min=loo[ok,i].min(),loo_max=loo[ok,i].max(),
                    base=value0[i],change=value[i]-value0[i],change_se=paired[i],change_p=delta[i],
                    paired_groups=total,delta_std=s[i]-s0[i],delta_std_se=ds[i],
                    change_min=(loo[:,i]-loo0[:,i]).min(),change_max=(loo[:,i]-loo0[:,i]).max())


def run():
    grid=[]
    rows=[]
    for tag in m.c.TAGS:
        z=m.collect(tag)
        for k in range(3):
            for j,name in enumerate(m.CASES+EXTRA):
                if j<len(m.CASES):
                    grid.append(geo(z,tag,j,k))
                rows.extend(records(z,tag,name,k))
    t=pd.DataFrame(rows)
    use=t.model.eq('main')&t.field.isin(['y4','cib4'])&t.radius.eq(2.1)
    groups=t[use].groupby(['width','offset'])
    if (groups.size()!=18).any() or len(groups)!=len(a.GEO):
        raise ValueError('primary tests')
    t.loc[use,'holm']=groups.p.transform(holm)
    native=use&t.width.eq(6)
    t.loc[native,'sign_holm']=holm(t.loc[native,'sign'].values)
    print(t[native][['survey','term','field','groups','value','se','p','holm','sign_holm']].round(7).to_string(index=False))
    print(t[(t.width==6)&(t.model=='main')&t.field.isin(['any3','matched3'])][
            ['survey','term','field','value','se','p']].round(7).to_string(index=False))
    # Keep all cases for the two small apertures and catalog flags, and all widths for main tests.
    detail=t.width.eq(6)&t.field.isin(m.m.FIELDS)&~t.radius.isin([1.5,2.1])
    write_csv(m.OUT/'cylinder_fits.csv',t[~detail])
    write_csv(m.OUT/'cylinder_profiles.csv',t[detail])
    write_csv(m.OUT/'cylinder_geometry.csv',pd.DataFrame(grid))


if __name__=='__main__':
    run()
