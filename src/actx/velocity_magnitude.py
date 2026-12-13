"""Z18. Influence of the matched velocity slope and comparison with the original stacks."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import velocity_magnitude_data as v
from .cmass_moments import GEO,merge_blocks
from .compact import write_csv
from .inference import holm

d=v.d
OUT=d.OUT
SEED=407927
METHODS=['raw','within','matched','offset','matched_minus_raw','matched_minus_within','within_minus_raw']


def scores(total,gram,info):
    """Rows 0–2 are ratios. Row 3 fits a free sign offset averaged by matching weight."""
    n=len(gram)
    z=total.reshape(n,4,-1)
    den=gram.diagonal(axis1=1,axis2=2)
    if (den.sum(axis=0)<=den.max(axis=0)).any():
        raise ValueError('insufficient denominator')
    def values(x,h,k):
        b=x/h[...,None]
        offset=b[...,3,:]-k[...,None]/h[...,3,None]*b[...,2,:]
        a=b[...,0,:]
        w=b[...,1,:]
        e=b[...,2,:]
        return np.stack([a,w,e,offset,e-a,e-w,w-a],axis=-2)
    x=z.sum(axis=0)
    h=den.sum(axis=0)
    k=info[:,v.INFO.index('xsum')]
    r=k.sum(axis=0)
    value=values(x,h,r)
    deleted=values(x-z,h-den,r-k)
    eps=1.e-20
    change=values(x+1j*eps*z,h+1j*eps*den,r+1j*eps*k).imag/eps
    np.testing.assert_allclose(change.sum(axis=0),0.,atol=1.e-10)
    if not np.isfinite(value+change+deleted).all():
        raise ValueError('invalid moments')
    return tuple(g.reshape(*g.shape[:-1],*total.shape[2:]) for g in (value,change,deleted))


def support(tag,variant,z):
    g=z['gram'].sum(axis=0)
    k=np.diag(g)
    w=z['gram'][:,2,2]/k[2]
    detail=dict(zip(v.INFO,z['info'].sum(axis=0)))
    detail['max_coef']=z['info'][:,v.INFO.index('max_coef')].max()
    return dict(tag=tag,variant=variant,regions=len(w),effective=1./(w@w),peak=w.max(),
                uncovered=(w==0.).sum(),raw=k[0],within=k[1],matched=k[2],
                retained=k[2]/k[0],tail_share=detail['tail_squared']/k[2],
                within_even_unit=detail['within_even']/k[1],within_z_unit=detail['within_z']/k[1],
                matched_even_unit=detail['sensitivity_even']/k[2],matched_z_unit=detail['sensitivity_z']/k[2],
                **detail)


def sign_test(raw,draws=65535,seed=SEED):
    rng=np.random.default_rng(seed)
    obs=raw.sum(axis=0)
    upper=np.zeros(len(obs),int)
    both=upper.copy()
    for start in range(0,draws,1024):
        k=min(1024,draws-start)
        z=(2*rng.integers(0,2,(k,len(raw)),dtype=np.int8)-1)@raw
        tol=1.e-12*(1.+abs(obs))
        upper+=(z>=obs-tol).sum(axis=0)
        both+=(abs(z)>=abs(obs)-tol).sum(axis=0)
    return (upper+1.)/(draws+1.),(both+1.)/(draws+1.)


def grouping(block,value,score,raw,meta):
    # Restrict the sign and geographical checks to matched temperature contrasts.
    ix=[0,1,len(v.FIELDS)-1]
    s=score[:,2,ix,:2].reshape(len(block),-1)
    data=raw[:,2,ix,:2].reshape(len(block),-1)
    target=value[2,ix,:2].ravel()
    for width,offset in GEO:
        labels=merge_blocks(block,width,offset)
        _,k=np.unique(labels,return_inverse=True)
        m=k.max()+1
        y=np.zeros((m,len(target)))
        uncentered=y.copy()
        np.add.at(y,k,s)
        np.add.at(uncentered,k,data)
        err=np.sqrt((y*y).sum(axis=0)*m/(m-1))
        up,two=sign_test(uncentered,131071 if width==6. else 16383)
        for j,(field,r) in enumerate([(v.FIELDS[i],u) for i in ix for u in d.RADII[:2]]):
            t=target[j]/err[j]
            yield dict(**meta,width=width,offset=offset,regions=m,radius=r,field=field,
                       value=target[j],se=err[j],t=t,p=2.*student.sf(abs(t),m-1),
                       upper=student.sf(t,m-1),sign_upper=up[j],sign=two[j])


def output(z,tag,variant,tables):
    meta=dict(tag=tag,variant=variant)
    b=z['block']
    n=len(b)
    value,score,deleted=scores(z['total'],z['gram'],z['info'])
    e=np.sqrt((score*score).sum(axis=0)*n/(n-1))
    sup=support(tag,variant,z)
    tables['support'].append(sup)
    tables['geography'].extend(grouping(b,value,score,z['total'],meta))
    for i,name in enumerate(METHODS):
        for j,f in enumerate(v.FIELDS):
            for k,r in enumerate(d.RADII):
                y=value[i,j,k]
                err=e[i,j,k]
                stat=y/err
                delta=deleted[:,i,j,k]
                row=dict(**meta,method=name,field=f,radius=r,regions=n,value=y,se=err,t=stat,
                         p=2.*student.sf(abs(stat),n-1),upper=student.sf(stat,n-1),
                         delete_min=delta.min(),delete_max=delta.max())
                if name in ['matched','within']:
                    for kind in ['even','z']:
                        beta=sup[name+'_'+kind+'_unit']
                        row['bias_'+kind]=beta
                        row['explain_'+kind]=abs(y)/beta if beta else np.inf
                tables['values'].append(row)
    if variant in ['main','strict']:
        rows=[]
        for k,block in enumerate(b):
            row=dict(**meta,block=block,exposure=z['gram'][k,2,2],**dict(zip(v.INFO,z['info'][k])))
            for j in (0,1,len(v.FIELDS)-1):
                for i,radius in enumerate(d.RADII[:2]):
                    key=v.FIELDS[j]+'_'+str(radius)
                    row['score_'+key]=score[k,2,j,i]
                    row['total_'+key]=z['total'][k,2,j,i]
            rows.append(row)
        tables['regions'].extend(rows)


def adjust(t):
    t['family']='diagnostic'
    main=(t.tag=='lrg')&(t.variant=='main')&(t.method=='matched')&(t.radius<=2.1)
    for name,labels,field in [('temperature',['B','tsznull'],'upper'),('spectral',['B_minus_T'],'p')]:
        ix=main&t.field.isin(labels)
        if ix.sum()!=2*len(labels):
            raise ValueError('unexpected endpoints')
        t.loc[ix,'family']=name
        t.loc[ix,'adjusted']=holm(t.loc[ix,field].values)


def verify(t):
    old=pd.read_csv(OUT/'blackbody_aperture.csv')
    for tag in d.TAGS:
        s=t[(t.tag==tag)&(t.variant=='main')&(t.method=='raw')]
        u=old[(old.survey==tag)&(old['mode']=='signed')&old.field.isin(v.FIELDS)]
        for key in ['value','se']:
            def get(rows):
                return rows.set_index(['radius','field'])[key].sort_index()
            left,right=get(s),get(u)
            if not left.index.equals(right.index):
                raise ValueError('missing validation row')
            np.testing.assert_allclose(left,right,rtol=1.e-9,atol=2.e-11)


def run():
    out={k:[] for k in ['values','geography','support','regions']}
    for tag in d.TAGS:
        for variant,z in v.series(tag):
            output(z,tag,variant,out)
    t=pd.DataFrame(out['values'])
    verify(t)
    adjust(t)
    print(t.loc[t.family!='diagnostic',['field','radius','value','se','t','adjusted']].to_string(index=False))
    out['values']=t
    for name,rows in out.items():
        write_csv(OUT/f'velocity_magnitude_{name}.csv',pd.DataFrame(rows))


if __name__=='__main__':
    run()
