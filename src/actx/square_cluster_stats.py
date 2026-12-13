"""Z25c. Refit slopes, paired sensitivities and exact angular and redshift partitions."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import square_cluster as c
from .inference import group_sum,holm
from .ratios import fieller
from .compact import write_csv

a=c.a


def paired(z,j,k,width,offset):
    case=c.VERSIONS[j]
    base='west' if case in ('xray_clear','both_clear') else ('strict' if case=='strict20' else 'main')
    h=c.VERSIONS.index(base)
    den=z['d'][:,j,k]
    y,u,loo=a.scalar(den,z['num'][:,j,k])
    d0=z['d'][:,h,k]
    y0,u0,loo0=a.scalar(d0,z['num'][:,h,k])
    cell=a.merge_blocks(z['block'],width,offset)
    part=group_sum(den,cell)
    groups=(part>0.).sum()
    total=(group_sum(den+d0,cell)>0.).sum()
    if groups<4 or total<4:
        raise ValueError('too few areas')
    g=group_sum(u,cell)
    se=np.linalg.norm(g,axis=0)*np.sqrt(groups/(groups-1.))
    delta_se=np.linalg.norm(group_sum(u-u0,cell),axis=0)*np.sqrt(total/(total-1.))
    delta=y-y0
    p=2.*student.sf(abs(y/se),groups-1)
    if j==h:
        dp=np.full(len(y),np.nan)
    else:
        if delta_se.min()<=0. or not np.isfinite(delta_se).all():
            raise ArithmeticError('paired uncertainty')
        dp=2.*student.sf(abs(delta/delta_se),total-1)
    for i,(f,r) in enumerate(c.FIELDS):
        yield dict(case=case,term=c.TERMS[k],field=f,radius=r,width=width,offset=offset,
                 n=z['n'][:,j,0].sum(),rank=z['n'][:,j,1].sum(),info=den.sum(),groups=groups,
                 retained=den.sum()/d0.sum(),peak=part.max()/part.sum(),value=y[i],se=se[i],p=p[i],
                 max_influence=abs(g[:,i]).max()/se[i],loo_min=loo[:,i].min(),loo_max=loo[:,i].max(),
                 reference=base,change=delta[i],change_se=delta_se[i],change_p=dp[i],
                 change_low=(loo-loo0)[:,i].min(),change_high=(loo-loo0)[:,i].max())


def partition(z,k,idx):
    """Apply the same denominator on every disjoint part and take exact leave-one refits."""
    d=z['d'][:,0,k]
    b,u,l=a.scalar(d,z['num'][:,0,k])
    n=z['n'][:,0,0].sum()
    g=len(d)
    if (d<=0.).any() or abs(b).min()<1.e-12:
        raise ValueError('zero component')
    zpart=z['sets'][:,:,k,idx,:]
    v,w,loo=a.scalar(d,zpart[:,:,:3].reshape(len(d),-1))
    v=v.reshape(-1,3)
    w=w.reshape(g,-1,3)
    loo=loo.reshape(g,-1,3)
    frac=zpart[:,:,3].sum(axis=0)/n
    for terms in ([0,1,2,3],[3,4,5],[6,3],[7,8,9]):
        np.testing.assert_allclose(v[terms].sum(axis=0),[b[idx],b[idx],1.],atol=1.e-9)
        np.testing.assert_allclose(w[:,terms].sum(axis=1),np.c_[u[:,idx],u[:,idx],np.zeros(g)],atol=1.e-9)
        np.testing.assert_allclose(loo[:,terms].sum(axis=1),np.c_[l[:,idx],l[:,idx],np.ones(g)],atol=1.e-9)
        np.testing.assert_allclose(frac[terms].sum(),1.,atol=1.e-12)
    f,r=c.FIELDS[idx]
    for j,name in enumerate(c.SETS):
        wc=np.column_stack([w[:,j,0],u[:,idx]])
        cov=wc.T@wc*g/(g-1.)
        kind,low,hi=fieller(v[j,0],b[idx],cov,g)
        leave=loo[:,j,0]
        yield dict(term=c.TERMS[k],field=f,radius=r,subset=name,groups=g,n=zpart[:,j,3].sum(),
                  fraction=frac[j],exposure=v[j,2],value=v[j,0],se=np.sqrt(cov[0,0]),raw=v[j,1],
                  raw_se=np.linalg.norm(w[:,j,1])*np.sqrt(g/(g-1.)),loo_min=leave.min(),loo_max=leave.max(),
                  total=b[idx],share=v[j,0]/b[idx],set95=kind,low=low,high=hi)


def run():
    parts=[]
    fits=[]
    checks=[]
    for tag in c.m.o.SAMPLES:
        z=c.collect(tag)
        c.validate(z,c.m.collect(tag))
        checks.append(dict(survey=tag,n=z['n'][:,0,0].sum(),threshold_abs_q=z['limits'][0],
                           threshold_D=z['limits'][1],direct=z['n_sample'].item(),
                           err_act=z['err'][0],err_xray=z['err'][1]))
        for k in range(2):
            for i in range(len(c.FIELDS)):
                parts.extend(dict(survey=tag,**row) for row in partition(z,k,i))
            for j,case in enumerate(c.VERSIONS):
                for width,offset in a.GEO if case in ('main','outside20') else [a.GEO[0],(18.,0.)]:
                    fits.extend(dict(survey=tag,**row) for row in paired(z,j,k,width,offset))
    fit=pd.DataFrame(fits)
    part=pd.DataFrame(parts)
    sel=fit['case']=='outside20'
    by=fit[sel].groupby(['width','offset'])
    if (by.size()!=24).any():
        raise ArithmeticError('family')
    fit.loc[sel,'holm']=by.p.transform(holm)
    fit.loc[sel,'change_holm']=by.change_p.transform(holm)
    print(fit[sel&(fit.width==6)][['survey','term','field','radius','n','retained','value','se','holm',
        'change','change_se','change_holm']].round(6).to_string(index=False))
    print(part[(part.field=='y4')&(part.radius==1.5)&(part.term=='D')&part.subset.isin(c.ANGLES)][
        ['survey','subset','fraction','exposure','value','se','raw','share','set95','low','high']
        ].round(5).to_string(index=False))
    for name,data in [('fits',fit),('partition',part),('checks',pd.DataFrame(checks))]:
        write_csv(a.OUT/f'square_cluster_{name}.csv',data)


if __name__=='__main__':
    run()
