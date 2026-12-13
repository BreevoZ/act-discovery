"""Z25. Even galaxy-centered signals from repeated and distinct labels."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import velocity_square_sky as m
from .inference import group_sum,holm
from .cmass_moments import GEO,merge_blocks
from .compact import write_csv

OUT=m.OUT
OBS=[(field,radius) for field in m.FIELDS for radius in m.RADII]
SEED=243096
DRAWS=32767


def joint(g,s):
    """Pooled fit of D and X, including the optical Gram term in each influence."""
    full=g.sum(axis=0)
    c=np.linalg.cond(full)
    if not np.isfinite(c) or c>1.e8:
        raise ArithmeticError('weak joint design')
    inv=np.linalg.inv(full)
    beta=inv@s.sum(axis=0)
    response=inv@(s-g@beta)
    np.testing.assert_allclose(response.sum(axis=0),0.,atol=1.e-9)
    loo=np.linalg.solve(full-g,s.sum(axis=0)-s)
    return beta,response,loo


def area_contrast(g,s,j):
    """A separate slope of the other predictor in every area."""
    k=1-j
    scale=np.divide(g[:,j,k],g[:,k,k],out=np.zeros(len(g)),where=g[:,k,k]>0.)
    den=g[:,j,j]-scale*g[:,j,k]
    num=s[:,j]-scale[:,None]*s[:,k]
    if den.min()< -1.e-7 or abs(num[den<1.e-9]).max(initial=0.)>1.e-6:
        raise ArithmeticError('negative or empty partial information')
    return np.where(den<1.e-9,0.,den),np.where((den<1.e-9)[:,None],0.,num)


def scalar(d,s):
    y=s.sum(axis=0)
    v=d.sum()
    if not v>0. or d.min()<0. or d.max()>=v:
        raise ArithmeticError('degenerate area')
    beta=y/v
    influence=(s-d[:,None]*beta)/v
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-9)
    return beta,influence,(y-s)/(v-d)[:,None]


def estimate(g,s):
    """Four contributions, two joint slopes and two with area-specific adjustment."""
    d=g[:,0,0]
    result=[]
    for j,name in enumerate(['total','part_D','part_X','part_P']):
        result.append((name,*scalar(d,s[:,j]),d,s[:,j]))
    np.testing.assert_allclose(sum(v[1] for v in result[1:]),result[0][1],atol=1.e-9)
    np.testing.assert_allclose(sum(v[2] for v in result[1:]),result[0][2],atol=1.e-9)
    x=g[:,1:3,1:3]
    y=s[:,1:3]
    beta,u,loo=joint(x,y)
    for j,name in enumerate(['D','X']):
        # The residual information of the pooled target, with the other predictor global.
        a=np.eye(2)[j]
        k=1-j
        a[k]=-x[:,j,k].sum()/x[:,k,k].sum()
        power=np.einsum('i,gij,j->g',a,x,a)
        result.append(('joint_'+name,beta[j],u[:,j],loo[:,j],power,None))
        pl,num=area_contrast(x,y,j)
        result.append(('area_'+name,*scalar(pl,num),pl,num))
    return result


def sign_p(y):
    """Only for nonnegative per-area exposure and a sharp zero on each score."""
    rng=np.random.default_rng(SEED)
    measured=abs(y.sum(axis=0))
    hits=np.ones(y.shape[1],int)
    for i in range(0,DRAWS,512):
        w=2.*rng.integers(0,2,(min(DRAWS-i,512),len(y)),dtype=np.int8)-1.
        hits+=(abs(w@y)>=measured-1.e-11*(1.+measured)).sum(axis=0)
    return hits/(DRAWS+1.)


def design(data,tag,j):
    g=data['gram'][:,j]
    n=data['n'][:,j].sum()
    total=g.sum(axis=0)
    info=total[0,0]
    w=data['white'][:,j].sum(axis=0)
    row=dict(survey=tag,case=m.CASES[j],n=n,rank=data['rank'][:,j].sum(),
        area=len(g),info=info,equal=info**2/w[0,0],max_area=g[:,0,0].max()/info,
        correlation=total[1,2]/np.sqrt(total[1,1]*total[2,2]),
        condition=np.linalg.cond(total[1:3,1:3]))
    for i,key in enumerate(['total','D','X','P']):
        row[key+'_rms']=np.sqrt(total[i,i]/n)
        row[key+'_share']=total[i,0]/info
        row[key+'_kish']=w[i,i]**2/data['fourth'][:,j,i].sum()
    if abs(row['D_share']+row['X_share']+row['P_share']-1.)>1.e-9:
        raise ArithmeticError('reconstruction')
    return row

def table(block,g,s,tag,case):
    records=[]
    items=estimate(g,s)
    for width,offset in GEO if case=='main' else [GEO[0],(18.,0.)]:
        assignment=merge_blocks(block,width,offset)
        rows=[]
        for name,value,u,loo,d,raw in items:
            w=group_sum(u,assignment)
            den=group_sum(d,assignment)
            n=np.sum(den>1.e-9)
            se=np.linalg.norm(w,axis=0)*np.sqrt(n/(n-1.))
            if n<3 or np.any(se<=0.) or not np.isfinite(se).all():
                raise ArithmeticError('regional precision')
            p=2.*student.sf(abs(value/se),n-1)
            check=np.full_like(p,np.nan)
            if width==6 and raw is not None and name in ['total','area_D','area_X']:
                check=sign_p(raw)
            for i,(field,radius) in enumerate(OBS):
                rows.append(dict(survey=tag,case=case,term=name,width=width,offset=offset,groups=n,
                      field=field,radius=radius,value=value[i],se=se[i],p=p[i],sign=check[i],
                      native_loo_min=loo[:,i].min(),native_loo_max=loo[:,i].max(),
                      peak=den.max()/den.sum(),info=den.sum(),
                      max_influence=abs(w[:,i]).max()/se[i]))
        t=pd.DataFrame(rows)
        for key in ['joint','area']:
            use=t.term.str.startswith(key)&t.field.isin(['y4','cib4'])&t.radius.isin([1.5,2.1])
            if use.sum()!=8:
                raise ArithmeticError('families')
            t.loc[use,'adjusted']=holm(t.loc[use,'p'].to_numpy())
            if key=='area' and width==6:
                t.loc[use,'sign_holm']=holm(t.loc[use,'sign'].to_numpy())
        records.append(t)
    return pd.concat(records,ignore_index=True)


def run(tag):
    data=m.collect(tag)
    volumes=pd.DataFrame([design(data,tag,j) for j in range(len(m.CASES))])
    print(volumes.round(5).to_string(index=False))
    full=pd.concat([table(data['block'],data['gram'][:,j],data['score'][:,j],tag,name)
                   for j,name in enumerate(m.CASES)],ignore_index=True)
    for suffix,x in [('geometry',volumes),('fits',full)]:
        write_csv(OUT/f'velocity_square_{tag}_{suffix}.csv',x)
    print(full[(full.width==6)&(full['case']=='main')&full.adjusted.notna()][
              ['term','field','radius','value','se','p','adjusted','sign_holm']].round(6).to_string(index=False))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tag',choices=m.o.SAMPLES)
    run(p.parse_args().tag)
