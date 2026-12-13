"""Z27d. Is the east–west displacement control exceptional at its own radii?"""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_bearing as d
from .compact import write_csv
from .inference import group_sum,holm

b,a=d.b,d.b.a
ROLES=['measured','rotation','residual']


def summary(z,j,h,k):
    p=z['power'][:,j,h,k]
    q=p>0.
    if q.sum()<10:
        raise ValueError('sparse support')
    dim=len(d.FIELDS)
    y=z['score'][q,j,h,k]
    raw=np.concatenate([y,(y[:,0]-y[:,1])[:,None]],axis=1)
    center,u,loo=a.scalar(p[q],raw.reshape(q.sum(),-1))
    size=z['size'][:,j].sum(axis=0)
    areas=z['means'][q,j]
    totals=np.concatenate([areas,(areas[:,0]-areas[:,1])[:,None]],axis=1)
    means=totals.sum(axis=0)/size[0]
    for width,offset in a.GEO if j==0 and k in (0,3) else b.m.GROUPS:
        reg=a.merge_blocks(z['block'][q],width,offset)
        g=len(np.unique(reg))
        e=b.m.errors(u,reg)
        ux=group_sum(u,reg).reshape(g,3,dim)
        corr=(ux[:,0]*ux[:,1]).sum(axis=0)
        denom=np.linalg.norm(ux[:,0],axis=0)*np.linalg.norm(ux[:,1],axis=0)
        corr=np.divide(corr,denom,out=np.full(dim,np.nan),where=denom>0.)
        nonempty=(group_sum(abs(totals),reg)>1.e-14).sum(axis=0).ravel()
        if (np.any(~np.isfinite(e)&(nonempty>0))
            or np.any(abs(center[nonempty==0])>1.e-12)):
            raise ArithmeticError('nonempty degenerate measurement')
        for i,role in enumerate(ROLES):
            for f,field in enumerate(d.FIELDS):
                if width!=6 and field not in ['any','linked','unlinked','middle']:
                    continue
                l=i*dim+f
                yield dict(mask=d.MASKS[j],model=b.CASES[h],term=d.cx.TERMS[k],width=width,
                     offset=offset,groups=g,n=size[0],pairs=size[1],exposure=p.sum(),
                     role=role,field=field,mean=means[i,f],value=center[l],se=e[l],
                     nonempty=nonempty[l],p=(2.*student.sf(abs(center[l]/e[l]),g-1)
                          if nonempty[l]>=3 else np.nan),correlation=corr[f],
                     low=loo[:,l].min(),high=loo[:,l].max())


def check(t):
    ref=pd.read_csv(d.c.OUT/'cylinder_offset.csv')
    ref=ref[(ref.field=='any3')&(ref.role=='symmetric')&(ref.width==6)]
    old=t[(t.role=='measured')&(t.field=='any')&(t.width==6)&(t['mask']!='five')]
    merged=old.merge(ref,on=['survey','term','model','mask'],validate='one_to_one')
    if len(merged)!=len(old) or len(old)!=32:
        raise ValueError('missing angle check')
    for key in ['n','pairs','exposure','value','se']:
        np.testing.assert_allclose(merged[key+'_x'],merged[key+'_y'],atol=2.e-11,rtol=2.e-10)


def run():
    rec=[]
    for tag in d.cx.TAGS:
        z=d.collect(tag)
        for j in range(len(d.MASKS)):
            for h in range(len(b.CASES)):
                for k in range(len(d.cx.TERMS)):
                    rec.extend(dict(survey=tag,**u) for u in summary(z,j,h,k))
    t=pd.DataFrame(rec)
    check(t)
    use=t['mask'].eq('usual')&t.term.isin(['U','H'])&t.model.eq('main')&t.field.eq('any')
    group=t[use].groupby(['role','width','offset'])
    if (group.size()!=4).any() or len(group)!=3*len(a.GEO):
        raise ValueError('sensitivity grouping')
    t.loc[use,'adjusted']=group.p.transform(holm)
    print(t[use&(t.width==6)][['survey','term','role','value','se','adjusted','correlation']
          ].round(8).to_string(index=False))
    write_csv(d.c.OUT/'cylinder_bearing.csv',t)


if __name__=='__main__':
    run()
