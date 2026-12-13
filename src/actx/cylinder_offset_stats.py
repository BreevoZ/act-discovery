"""Z26e. Geographic paired errors on short ACT displacements."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cylinder_offset as o
from .inference import group_sum,holm
from .compact import write_csv

a=o.m.a
ROLES=o.LABELS+['difference','center_quadratic','selection']


def matrices(p,y):
    """Hold predictor and mask fixed for center and symmetric prediction."""
    if y.shape[:3]!=(len(p),2,4) or p.shape[1]!=2:
        raise ValueError('paired regression')
    parent,u0,q0=a.scalar(p[:,0],y[:,0,0])
    diff=y[:,1,0]-y[:,1,1]
    poly=y[:,1,0]-y[:,1,3]
    data=np.concatenate([y[:,1],diff[:,None],poly[:,None]],axis=1)
    raw=data.reshape(len(y),-1)
    b,u,q=a.scalar(p[:,1],raw)
    b=b.reshape(data.shape[1:])
    u=u.reshape(data.shape)
    q=q.reshape(data.shape)
    return (parent,np.vstack([b,b[0]-parent]),np.concatenate([u,(u[:,0]-u0)[:,None]],axis=1),
            np.concatenate([q,(q[:,0]-q0)[:,None]],axis=1))


def series(z,j,k,h):
    p=z['den'][:,j,:,k,h]
    y=z['num'][:,j,:,k,h]
    count=z['n'][:,j]
    parent,b,u,q=matrices(p,y)
    if not (0<p[:,1].sum()<=p[:,0].sum()+1.e-6):
        raise ArithmeticError('selection increased exposure')
    for width,offset in a.GEO if j==k==0 and h in (0,3) else o.m.GROUPS:
        group=a.merge_blocks(z['block'],width,offset)
        for i,key in enumerate(ROLES):
            m=int(key!='selection')
            take=p[:,m]>0.
            reg=group[take]
            w=group_sum(p[take,m],reg)
            gn=group_sum(u[take,i],reg)
            g=len(w)
            if g<4:
                raise ValueError('geographic support')
            se=np.linalg.norm(gn,axis=0)*np.sqrt(g/(g-1.))
            for f,field in enumerate(o.FIELDS):
                if field=='any3' and j>=2:
                    continue
                if se[f]<=1.e-14:
                    raise ArithmeticError('zero error')
                yield dict(mask=o.MASKS[j],model=o.MODELS[k],term=o.cx.TERMS[h],width=width,
                     offset=offset,groups=g,peak=w.max()/w.sum(),role=key,field=field,
                     full=count[:,0,0].sum(),n=count[:,1,0].sum(),pairs=count[:,1,1].sum(),
                     exposure=p[:,1].sum(),retained=p[:,1].sum()/p[:,0].sum(),parent=parent[f],
                     value=b[i,f],se=se[f],p=2.*student.sf(abs(b[i,f]/se[f]),g-1),
                     low=q[take,i,f].min(),high=q[take,i,f].max())


def references(t):
    ref=pd.read_csv(o.c.OUT/'cylinder_controls.csv')
    ref=ref[ref['case'].isin(o.MODELS)&(ref.place=='act')&(ref.width==6)&ref.field.isin(o.FIELDS)]
    out=t[(t.role=='center')&(t.width==6)&(t['mask']=='usual')]
    both=ref.rename(columns={'case':'model'}).merge(out,on=['survey','term','field','model'],
                                                    validate='one_to_one')
    if len(both)!=80:
        raise ValueError('parent coverage')
    np.testing.assert_allclose(both.value_x,both.parent,atol=2.e-10)


def run():
    rows=[]
    checks=[]
    for tag in o.cx.TAGS:
        z=o.collect(tag)
        checks.append(dict(survey=tag,n=z['n'][:,0,0,0].sum(),valid=z['valid'].sum(),
              clear=z['clear'].sum(),**dict(zip(o.FIELDS[:4],z['err'].max(axis=0)))))
        for j,_ in enumerate(o.MASKS):
            for k,_ in enumerate(o.MODELS):
                for h,_ in enumerate(o.cx.TERMS):
                    rows.extend(dict(survey=tag,**row) for row in series(z,j,k,h))
    t=pd.DataFrame(rows)
    references(t)
    pick=(t['mask']=='usual')&t.model.eq('main')&t.term.isin(['U','H'])&t.role.isin(['symmetric','difference'])
    for key,fields,n in [('y',['y4','cib4'],8),('angular',['any3'],4)]:
        use=pick&t.field.isin(fields)
        groups=t[use].groupby(['width','offset','role'])
        if len(groups)!=2*len(a.GEO) or (groups.size()!=n).any():
            raise ValueError('family support')
        t.loc[use,'adjusted']=groups.p.transform(holm)
        t.loc[use,'family']=key
    print(t[t.adjusted.notna()&(t.width==6)][
      ['survey','term','field','role','value','se','p','adjusted']].round(7).to_string(index=False))
    write_csv(o.c.OUT/'cylinder_offset.csv',t)
    write_csv(o.c.OUT/'cylinder_offset_checks.csv',pd.DataFrame(checks))


if __name__=='__main__':
    run()
