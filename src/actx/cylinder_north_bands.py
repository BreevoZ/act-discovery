"""Z27c. Transfer the annular test to eRASS1 and quantify repeated-source effects."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_band_stats as st
from .compact import write_csv
from .inference import group_sum,holm

b,c,a=st.b,st.c,st.a
cx=b.cx
NAMES=['middle','difference','inner','outer','edges']


def sources(tab,ref):
    """All potential incidences in the open optical annulus by independent spherical distances."""
    xyz=c.points(tab.ra.values,tab.dec.values)
    chi=tab.chi.values
    search=ref.tree.query_ball_point(xyz,c.R/chi,workers=3,return_sorted=True)
    i=np.repeat(np.arange(len(tab)),[len(x) for x in search])
    j=np.concatenate(search).astype(int)
    v=xyz[i]
    w=ref.points[j]
    ang=np.arctan2(np.linalg.norm(np.cross(v,w),axis=1),(v*w).sum(axis=1))
    k=b.band(b.area_variable(2.*np.sin(ang*.5),chi[i]))
    use=(k>=1)&(k<=10)
    return i[use],j[use],k[use]-1


def rows(ind):
    """Per-pair contribution, in units of a tenth of the annulus."""
    if (ind<0).any() or (ind>=10).any():
        raise ValueError('outside the annulus')
    inner=(ind<2)/2.
    outer=(ind>=8)/2.
    mid=((ind>=2)&(ind<8))/6.
    edges=(inner+outer)/2.
    return np.column_stack([mid,mid-edges,inner,outer,edges])


def contributions(n,i,j,k,unit):
    labels,inv,repeats=np.unique(j,return_inverse=True,return_counts=True)
    what=rows(k)
    inv=inv.ravel()
    if unit:
        what/=repeats[inv,None]
    y=np.zeros((n,len(NAMES)))
    np.add.at(y,i,what)
    weight=6.*y[:,0]+4.*y[:,4]
    np.testing.assert_allclose(weight.sum(),len(labels) if unit else len(i),atol=1.e-8)
    np.testing.assert_allclose(y[:,0]-y[:,4],y[:,1],atol=1.e-12)
    return y,what,inv,repeats


def primary(tag,ref):
    tab,t,block,xyz,z,flag=b.populations(tag,'north')
    np.testing.assert_equal(ref.points,xyz)
    np.testing.assert_equal(ref.z,z)
    i,j,k=sources(tab,ref)
    red=tab.z.values[i]
    best=abs(red-z[j])<.03*(1.+red)
    photo=(np.isfinite(ref.phot[j])&(ref.phot[j]>0.)&(abs(red-ref.phot[j])<.03*(1.+red)))
    x=c.evaluate(t)
    by=tab.groupby('block').indices
    for model in b.CASES:
        net=np.zeros(len(t))
        den=np.zeros(len(block))
        for g,cell in enumerate(block):
            idx=by[cell]
            r,p,rank=b.m.projection(tab.iloc[idx],t[idx],x[idx],model)
            net[idx]=r[:,0]
            den[g]=p[0]
        for name,h in [('best',best),('photo',photo),('angular',np.ones(len(i),bool)),('other',~best)]:
            for unit in [False,True] if name in ('best','photo') else [False]:
                ic,jc,kc=i[h],j[h],k[h]
                y,mat,inv,count=contributions(len(t),ic,jc,kc,unit)
                if len(count)==0:
                    raise ArithmeticError('empty profile')
                source=group_sum(net[ic,None]*mat,inv)/den.sum()
                raw=group_sum(net[:,None]*y,tab.block.values)
                beta,u,leave=a.scalar(den,raw)
                se=b.m.errors(u,block)
                np.testing.assert_allclose(source.sum(axis=0),beta,atol=1.e-11)
                drop=beta-source
                for l,label in enumerate(NAMES):
                    observed=y[:,l].mean()
                    valid=np.isfinite(se[l])
                    mask=mat[:,l]!=0.
                    yield dict(survey=tag,model=model,tracer=name,weight='unit' if unit else 'pairs',
                       band=label,n=len(tab),groups=len(block),systems=len(count),pairs=len(ic),
                       contributing_pairs=mask.sum(),contributing_systems=len(np.unique(jc[mask])),
                       maximum=count.max(),mean=observed,value=beta[l],se=se[l],
                       relative=beta[l]/observed if label!='difference' and observed>0. else np.nan,
                       one=student.cdf(beta[l]/se[l],len(block)-1) if valid else np.nan,
                       source_min=drop[:,l].min(),source_max=drop[:,l].max(),
                       source_peak=abs(source[:,l]).max(),area_min=leave[:,l].min(),area_max=leave[:,l].max())


def run():
    frame,benchmark=st.data('north')
    ref=cx.xr.catalogs()[0]
    t=pd.DataFrame([r for tag in cx.TAGS for r in primary(tag,ref)])
    pairs=t[t.weight.eq('pairs')&t.tracer.ne('photo')].replace(
        {'tracer':{'best':'matched','angular':'all'}})
    test=pairs.merge(frame[(frame.width==6)&(frame.term=='U')],on=['survey','model','band','tracer'],
                     validate='one_to_one')
    if len(test)!=len(pairs):
        raise ValueError('profile coverage')
    for k in ['value','mean','se']:
        np.testing.assert_allclose(test[k+'_x'],test[k+'_y'],atol=2.e-11)
    for _,part in t[t.tracer.isin(['photo','best'])&t.band.isin(st.PRIMARY)].groupby(
                      ['model','tracer','weight']):
        if len(part)!=4:
            raise ValueError('profile prediction')
        if part.one.notna().all():
            t.loc[part.index,'adjusted']=holm(part.one.values)
    print(t[(t.model=='main')&t.adjusted.notna()][['survey','tracer','weight','band','systems','pairs',
          'mean','value','se','source_min','source_max','adjusted']].round(7).to_string(index=False))
    write_csv(c.OUT/'cylinder_north_bands.csv',frame)
    write_csv(c.OUT/'cylinder_north_benchmark.csv',benchmark)
    write_csv(c.OUT/'cylinder_north_sources.csv',t)


if __name__=='__main__':
    run()
