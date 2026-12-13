"""Z25d. Paired slopes, mask shifts and controls for repeated and distinct labels."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import square_offset as d
from .compact import write_csv
from .inference import group_sum,holm

a=d.a
NEAR=['center','symmetric','diff','odd','quadratic','center_quadratic']
FAR=NEAR[:4]


def centered(raw,near):
    if raw.shape[1]!=4:
        raise ValueError('label order')
    pieces=[raw[:,0],raw[:,1],raw[:,0]-raw[:,1],raw[:,2]]
    if near:
        pieces+=[raw[:,3],raw[:,0]-raw[:,3]]
    return np.column_stack(pieces)


def series(z,j,k,l):
    n=z['n'][:,j,k]
    q=z['n'][:,j,0,0].sum()
    g=z['d'][:,j,k,l]
    full=z['d'][:,j,0,l]
    news=NEAR if k==1 else FAR
    raw=centered(z['num'][:,j,k,l],k==1)
    y,u,loo=a.scalar(g,raw)
    y0,u0,l0=a.scalar(full,z['num'][:,j,0,l,0])
    ncols=len(d.OBS)
    change=y[:ncols]-y0
    v=u[:,:ncols]-u0
    deletions=loo[:,:ncols]-l0
    if not (0.<g.sum()<=full.sum()+1.e-6):
        raise ArithmeticError('partial information after restriction')
    main=j<2 and k==1
    sharp=np.full_like(y,np.nan)
    if main:
        sharp=a.sign_p(raw)
    for width,offset in a.GEO if main else [a.GEO[0],(18.,0.)]:
        reg=a.merge_blocks(z['block'],width,offset)
        den=group_sum(g,reg)
        groups=(den>0.).sum()
        groups0=(group_sum(full,reg)>0.).sum()
        if groups<4:
            raise ArithmeticError('group support')
        e=group_sum(u,reg)
        f=group_sum(v,reg)
        err=np.linalg.norm(e,axis=0)*np.sqrt(groups/(groups-1.))
        se=np.linalg.norm(f,axis=0)*np.sqrt(groups0/(groups0-1.))
        if err.min()<=0. or se.min()<=0.:
            raise ArithmeticError('unidentified paired error')
        p=2.*student.sf(abs(y/err),groups-1)
        p0=2.*student.sf(abs(change/se),groups0-1)
        for i,(field,radius) in enumerate(d.OBS):
            common=dict(parent=d.PARENTS[j],band=d.MODES[k],term=d.c.TERMS[l],width=width,
                 offset=offset,field=field,radius=radius,n=n[:,0].sum(),pairs=n[:,2].sum(),
                 prop=n[:,0].sum()/q,exposure=g.sum(),retained=g.sum()/full.sum(),
                 peak=den.max()/den.sum(),total=y0[i])
            yield dict(**common,role='selection',groups=groups0,value=change[i],se=se[i],p=p0[i],
                   loo_min=deletions[:,i].min(),loo_max=deletions[:,i].max(),
                   max_influence=abs(f[:,i]).max()/se[i],rho_selection=1.,sign=np.nan)
            for h,key in enumerate(news):
                b=i+h*ncols
                cov=e[:,b]@f[:,i]/(np.linalg.norm(e[:,b])*np.linalg.norm(f[:,i]))
                yield dict(**common,role=key,groups=groups,value=y[b],se=err[b],p=p[b],
                     loo_min=loo[:,b].min(),loo_max=loo[:,b].max(),
                     max_influence=abs(e[:,b]).max()/err[b],rho_selection=cov,
                     sign=sharp[b] if width==6 else np.nan)


def run():
    cat=d.c.cp.Catalogs.read()
    rows=[]
    checks=[]
    verified=False
    for tag in d.m.o.SAMPLES:
        z,verified=d.collect(tag,cat,verified)
        checks.append(dict(survey=tag,n=z['n'][:,0,0,0].sum(),blocks=len(z['block']),
                     valid=z['valid'].sum(),clear=z['clear'].sum(),
                     **dict(zip(d.eo.FIELDS,z['mx'].max(axis=0)))))
        for j in range(len(d.PARENTS)):
            for k in [1,2]:
                for l in range(2):
                    rows.extend(dict(survey=tag,**r) for r in series(z,j,k,l))
    t=pd.DataFrame(rows)
    use=t.parent.isin(['main','outside20'])&t.band.eq('near')&t.field.isin(['y4','cib4'])
    family=use&t.role.isin(['diff','symmetric'])
    by=['width','offset','role']
    subsets=t[family].groupby(by)
    if (subsets.size()!=48).any() or len(subsets)!=2*len(a.GEO):
        raise ValueError('adjustment size')
    t.loc[family,'adjusted']=subsets.p.transform(holm)
    native=family&t.width.eq(6.)
    t.loc[native,'sign_holm']=t[native].groupby(by).sign.transform(holm)
    print(t[native&t.role.eq('diff')&t.field.eq('y4')][
        ['survey','parent','term','radius','n','value','se','p','adjusted','sign_holm']
        ].round(6).to_string(index=False))
    print(t[native].groupby('role').adjusted.min())
    for name,tab in [('checks',pd.DataFrame(checks)),('fits',t)]:
        write_csv(a.OUT/f'square_offset_{name}.csv',tab)


if __name__=='__main__':
    run()
