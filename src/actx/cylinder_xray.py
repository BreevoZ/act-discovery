"""Z26c. Transfer the three signed geometry predictions to a separate X-ray footprint."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_sky as d,width_xray as xr
from .compact import write_csv
from .inference import group_sum,holm

c,a=d.c,d.a
TAGS=['lrg','cmass']
PLACES=['north','overlap','act']
MODELS=['main','core','rich']
TERMS=d.TERMS+['H']
VECTOR=np.array([1.,-1.,-1.])/np.sqrt(3.)
DIRECTION=np.array([1.,-1.,-1.,1.])
SEED=6026811


def boundaries(tag):
    if tag not in TAGS:
        raise ValueError('red samples')
    lo,_=c.cd.DOMAIN[tag]
    return c.linear.radial()([lo,.70])+np.array([c.L,-c.L])


def north(tag):
    data=c.sources(tag)
    lo,hi=boundaries(tag)
    tab=data[(data.dec>25.)&data.chi.between(lo,hi)].copy()
    tab=tab[xr.west(tab)].copy().reset_index(drop=True)
    tab['block']=c.vd.cells(tab)
    z=c.Grid(data,tab.chi.min())
    t=z.evaluate(tab)
    n,err=c.audit(tab,z,t,limit=32)
    full=c.vd.sample(tag)
    if (np.isin(tab.id.values,full.id.values).any() or
        tab.dec.min()-full.dec.max()<2. or err.max()>2.e-9):
        raise ValueError('disjoint selection or distance check')
    return tab,t


def samples(tag):
    tab,t=north(tag)
    yield 'north',tab,t
    full,_,tab,t,_,_=c.collect(tag)
    lo,hi=boundaries(tag)
    low=tab.chi.between(lo,hi).values
    u=tab.iloc[low].reset_index(drop=True)
    t=t[low]
    west=xr.west(u)
    yield 'overlap',u.iloc[west].reset_index(drop=True),t[west]
    yield 'act',u,t


def exposure(tab,t,x,case):
    z=d.design(tab,t,case)
    info,r=d.partial(z,x,t[:,0],np.ones(len(t)))
    # The three individually residualized columns can recover the score before mutual adjustment.
    G=info['gram']
    signal=r@((G@VECTOR)/info['d'])
    den=np.r_[info['d'],VECTOR@G@VECTOR]
    weight=np.column_stack([r,signal])
    np.testing.assert_allclose(weight.T@z,0.,atol=1.e-7)
    np.testing.assert_allclose((weight*weight).sum(axis=0),den,atol=1.e-7,rtol=1.e-10)
    np.testing.assert_allclose(signal@(x@VECTOR),den[-1],rtol=1.e-10,atol=1.e-8)
    return weight,den


def deletions(net,den,i,j):
    """Leave out each source wherever it was the only angular match."""
    uniq,inverse,multiple=np.unique(j,return_inverse=True,return_counts=True)
    if not len(uniq):
        return dict(distinct=0,pairs=0,galaxies=0,maximum=0),np.zeros((0,net.shape[1]))
    rows,hit=np.unique(i,return_counts=True)
    keep=np.bincount(i,minlength=len(net))[i]==1
    influence=np.zeros((len(uniq),net.shape[1]))
    np.add.at(influence,inverse.ravel()[keep],net[i[keep]])
    full=net[rows].sum(axis=0)
    leave=(full-influence)/den.sum(axis=0)
    return dict(distinct=len(uniq),pairs=len(i),galaxies=len(rows),maximum=multiple.max()),leave


def signs(raw,select):
    rng=np.random.default_rng(SEED)
    y=raw*select
    actual=y.sum(axis=0)
    scores=np.ones(y.shape[1],int)
    for j in range(0,65535,1024):
        m=min(65535-j,1024)
        flip=2.*rng.integers(2,size=(m,len(y)),dtype=np.int8)-1.
        scores+=((flip@y)>=actual-1.e-11*(1.+abs(actual))).sum(axis=0)
    return scores/65536.


def fit(tab,t,block,res,i,j,case):
    cols=list(res)
    y=np.column_stack(list(res.values()))
    x=c.evaluate(t)
    positions=tab.groupby('block').indices
    raw=[]
    net=np.zeros((len(tab),4))
    power=[]
    for b in block:
        idx=positions[b]
        net[idx],p=exposure(tab.iloc[idx],t[idx],x[idx],case)
        power.append(p)
        raw.append(net[idx].T@y[idx])
    P=np.array(power)
    Y=np.array(raw)
    detail,drop=deletions(net,P,i,j)
    ang=cols.index('any3')
    if detail['galaxies']!=y[:,ang].sum():
        raise ArithmeticError('incidence')
    sharp=signs(Y[:,:,ang],DIRECTION)
    bycell=group_sum(y,tab.block.values)
    data=[]
    for k,term in enumerate(TERMS):
        beta,u,loo=a.scalar(P[:,k],Y[:,k])
        for width,offset in a.GEO if case=='main' else [a.GEO[0],(18.,0.)]:
            reg=a.merge_blocks(block,width,offset)
            score=group_sum(u,reg)
            count=group_sum(bycell,reg)
            exposure0=group_sum(P[:,k],reg)
            g=len(score)
            se=np.linalg.norm(score,axis=0)*np.sqrt(g/(g-1.)) if g>1 else np.full(len(beta),np.nan)
            for l,key in enumerate(cols):
                if width!=6 and key not in ('any3','best','photo','unmatched_z','shifted'):
                    continue
                valid=g>=3 and se[l]>1.e-14
                p=student.sf(beta[l]*DIRECTION[k]/se[l],g-1) if valid else np.nan
                two=2.*student.sf(abs(beta[l]/se[l]),g-1) if valid else np.nan
                record=dict(model=case,term=term,width=width,offset=offset,field=key,groups=g,
                    n=len(tab),total=y[:,l].sum(),nonempty=(count[:,l]>0.).sum(),
                    value=beta[l],se=se[l] if valid else np.nan,one=p,two=two,
                    peak=exposure0.max()/exposure0.sum(),max_influence=abs(score[:,l]).max()/se[l]
                       if valid else np.nan,exposure=P[:,k].sum(),low=loo[:,l].min(),high=loo[:,l].max())
                if key=='any3' and width==6:
                    record.update(**detail,sign=sharp[k] if valid else np.nan,
                          source_min=drop[:,k].min() if len(drop) else np.nan,
                          source_max=drop[:,k].max() if len(drop) else np.nan)
                data.append(record)
    return data


def run():
    xray,act=xr.catalogs()
    rows=[]
    checks=[]
    for tag in TAGS:
        north_ids=None
        for label,table,t in samples(tag):
            use,block=c.subset(table,t)
            tab=table.loc[use].reset_index(drop=True)
            ref=act if label=='act' else xray
            value,i,j=xr.matches(tab,ref,act=label=='act')
            if label=='north':
                north_ids=np.unique(j)
            if label=='overlap' and len(np.intersect1d(north_ids,j)):
                raise ValueError('footprint overlap')
            checks.append(dict(survey=tag,place=label,candidates=len(table),n=len(tab),areas=len(block),
                      min_dec=tab.dec.min(),max_dec=tab.dec.max(),systems=len(np.unique(j)),
                      **{key:col.sum() for key,col in value.items()}))
            for case in MODELS:
                for row in fit(tab,t[use],block,value,i,j,case):
                    rows.append(dict(survey=tag,place=label,**row))
    df=pd.DataFrame(rows)
    use=(df.place=='north')&df.model.eq('main')
    ang=use&df.field.eq('any3')
    families=[('primary',ang&df.term.eq('H'),'one',2),
              ('individual',ang&df.term.ne('H'),'one',6),
              ('controls',use&df.term.eq('H')&df.field.isin(['shifted','unmatched_z']),'two',4)]
    for group,sel,col,n in families:
        for _,part in df[sel].groupby(['width','offset']):
            if len(part)!=n:
                raise ArithmeticError('family size')
            if part[col].notna().all():
                df.loc[part.index,'adjusted']=holm(part[col].values)
            df.loc[part.index,'family']=group
    primary=ang&(df.width==6)&df.term.eq('H')
    if df.loc[primary,'sign'].notna().all():
        df.loc[primary,'sign_holm']=holm(df.loc[primary,'sign'].values)
    print(pd.DataFrame(checks).round(4).to_string(index=False))
    print(df[(df.width==6)&(df.family.notna())][
       ['survey','term','field','groups','value','se','one','two','adjusted','sign','sign_holm']
        ].round(7).to_string(index=False))
    write_csv(c.OUT/'cylinder_xray.csv',df)
    write_csv(c.OUT/'cylinder_xray_counts.csv',pd.DataFrame(checks))


if __name__=='__main__':
    run()
