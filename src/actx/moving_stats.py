"""Z28. Cross-radius response matrices and paired geographic tests."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import moving_radius as s
from .compact import write_csv
from .inference import group_sum,holm

r,al,a=s.r,s.al,s.m.a
EXTRA=['y4_minus_cib4','B_minus_T']
ALL=s.FIELDS+EXTRA
Y=['y4','cib4']
NULL=['other','T','usable']
CHECK=Y+NULL+['matched','spectra','B','triple','inside_y4','outside_y4',
                'inside_cib4','outside_cib4','area5']+EXTRA
STAGES=['design','pixels','bands','matrix','alignment','areas']


def inventory(tag,z):
    original,eligible,edge=z['parent'].sum(axis=0)
    n0,ng,diff,strict=z['fine'].sum(axis=0)
    px=z['pixels'].sum(axis=0)
    area=z['area_error'].max(axis=0)
    for j,(model,floor) in enumerate(zip(r.MODELS,r.FLOORS)):
        sample=z['n'][:,j]
        keep=sample>0
        g=keep.sum()
        n=sample.sum()
        gram=z['gram'][:,j].sum(axis=0)
        diag=np.diag(gram)
        scale=np.sqrt(diag)
        norm=gram/scale[:,None]/scale
        for k,radius in enumerate(al.RADII):
            rank=z['rank'][keep,j,k]
            yield 'design',dict(survey=tag,model=model,coverage=floor,optical=radius,
                 initial=original,common=eligible,belt=edge,coverage_count=z['support'][:,j].sum(),
                 n=n,groups=g,smallest=sample[keep].min(),largest=sample.max(),
                 rank=rank.sum(),saturated=np.sum(rank==sample[keep]),
                 rank_fraction=rank.sum()/n,mean_count=z['count'][:,j,k].sum()/n,
                 rms=np.sqrt(diag[k]/n),max_abs=z['peak'][:,j,k].max(),
                 effective=diag[k]**2/z['fourth'][:,j,k].sum(),
                 peak=z['gram'][:,j,k,k].max()/diag[k],
                 corr8=norm[k,0],corr12=norm[k,1],corr16=norm[k,2])
    pix=z['comparison']
    comparison=pix.sum(axis=0)
    for j,rad in enumerate(al.RADII):
        for k in range(5):
            for m,name in enumerate(s.cell.FIELDS):
                v=comparison[j,k,m]
                yield 'pixels',dict(survey=tag,radius=rad,band=k+1,field=name,
                    pixels=px[0],valid=px[1],inside=px[2],checked=n0,common=ng,
                    changes=diff,changes_strict=strict,area_error=area[0,j,k],
                    fine_area_error=area[1,j,k],mean_delta=v[0]/ng,
                    rms_delta=np.sqrt(v[1]/ng),rms=np.sqrt(v[3]/ng),
                    max_delta=pix[:,j,k,m,2].max(),direct=int(z['direct'][:,0].sum()),
                    absolute=z['direct'][:,1].max(),spectra=int(z['direct'][:,2].sum()),
                    catalog=int(z['direct'][:,3].sum()))


def differences(x):
    i,j,k,m=[s.FIELDS.index(f) for f in ['y4','cib4','B','T']]
    return np.concatenate([x,(x[...,i]-x[...,j])[...,None],(x[...,k]-x[...,m])[...,None]],axis=-1)


def model_data(z,j):
    use=z['n'][:,j]>0
    n=z['n'][use,j]
    block=z['block'][use]
    # Center and measurement scales are the last two axes.
    bands=np.moveaxis(differences(z['response'][use,j]),[1,2],[-2,-1])
    fields=np.moveaxis(differences(z['total'][use,j]),1,-1)
    if bands.shape!=(len(n),5,len(ALL),3,3) or fields.shape!=bands.shape[:3]+(3,):
        raise ArithmeticError('bad axes')
    return n,block,bands,fields


def grouped(u):
    return np.linalg.norm(u,axis=0)*np.sqrt(len(u)/(len(u)-1.))


def measure(matrix,score,loo,key):
    """Trace and prechosen two-scale cross differences."""
    w=al.WEIGHTS[key]
    val=(matrix*w).sum()
    delta=np.einsum('gij,ij->g',score,w)
    se=grouped(delta)
    d=(loo*w).sum(axis=(1,2))
    ok=se>1.e-14
    stat=val/se if ok else np.nan
    p=student.sf(stat,len(score)-1) if ok else 1.
    return dict(value=val,se=se if ok else np.nan,stat=stat,one=p,defined=ok,
              max_influence=abs(delta).max()/se if ok else np.nan,
              low=d.min(),high=d.max(),two=2.*min(p,student.cdf(stat,len(score)-1)) if ok else 1.)


def full(matrix,score,loo,check):
    result=al.directions(matrix,score,check=check)
    del result['groups']
    v=al.eigenvalues(loo)[:,0]
    if result['defined']:
        w=np.array([result[f'w{k}'] for k in (8,12,16)])
        result['max_influence']=abs(w@score@w).max()/result['se']
    return dict(**result,low=v.min(),high=v.max())


def tests(info,n,block,matrix,u,loo):
    name=info['field']
    for width,offset in a.GEO if name in CHECK else a.GEO[:1]:
        geo=a.merge_blocks(block,width,offset)
        score=group_sum(u,geo)
        ref=dict(**info,n=n.sum(),groups=len(score),width=width,offset=offset)
        if width==6:
            for key in list(al.WEIGHTS)[1:]:
                yield 'alignment',dict(**ref,test=key,**measure(matrix,score,loo,key))
        tr=measure(matrix,score,loo,'trace')
        yield 'alignment',dict(**ref,test='trace',**tr)
        value=full(matrix,score,loo,check=width==6 and info['model']=='joint')
        yield 'alignment',dict(**ref,test='all',**value)


def entries(info,n,beta,u,means):
    se=grouped(u)
    for j,ro in enumerate(al.RADII):
        for k,rm in enumerate(al.RADII):
            yield dict(**info,optical=ro,measured=rm,n=n.sum(),groups=len(n),mean=means[k],
                  value=beta[j,k],se=se[j,k])


def estimates(tag,z):
    yield from inventory(tag,z)
    for j,model in enumerate(r.MODELS):
        n,block,bands,fields=model_data(z,j)
        cfg=dict(survey=tag,model=model)
        b,v,_=al.matrices(bands,n)
        mu=fields.sum(axis=0)/n.sum()
        for q in range(len(s.FIELDS)):
            for k in range(5):
                data=dict(**cfg,field=ALL[q],band=k+1)
                for entry in entries(data,n,b[k,q],v[:,k,q],mu[k,q]):
                    yield 'bands',entry
        for label,w in al.FILTERS.items():
            raw=np.einsum('gcfij,c->gfij',bands,w)
            means=np.einsum('cfi,c->fi',mu,w)
            beta,u,loo=al.matrices(raw,n)
            np.testing.assert_allclose(beta,np.einsum('cfij,c->fij',b,w),atol=1.e-11)
            np.testing.assert_allclose(u,np.einsum('gcfij,c->gfij',v,w),atol=1.e-11)
            for q,field in enumerate(ALL):
                meta=dict(**cfg,filter=label,field=field)
                for entry in entries(meta,n,beta[q],u[:,q],means[q]):
                    yield 'matrix',entry
                yield from tests(meta,n,block,beta[q],u[:,q],loo[:,q])
                if model=='joint' and field in Y+NULL+['matched','spectra']:
                    for area,size,x in zip(block,n,raw[:,q]):
                        tot={f's{int(a1)}_{int(a2)}':x[i,k] for i,a1 in enumerate(al.RADII)
                             for k,a2 in enumerate(al.RADII)}
                        yield 'areas',dict(**meta,block=area,n=size,**tot)


def adjust(t):
    main=t.test.isin(['trace','all'])
    for key,select,prob,size in [('maps',main&t.field.isin(Y),'one',8),
                               ('catalog',main&t.field.eq('matched'),'one',4),
                               ('controls',t.test.eq('trace')&t.field.isin(NULL),'two',6)]:
        choices=t[select].groupby(['model','filter','width','offset'])
        if (choices.size()!=size).any() or len(choices)!=2*len(r.MODELS)*len(a.GEO):
            raise ValueError('incomplete family')
        t.loc[select,'family']=key
        t.loc[select,'adjusted']=choices[prob].transform(holm)


def run():
    dest={name:[] for name in STAGES}
    for tag in r.cx.TAGS:
        z=s.collect(tag,read_only=True)
        for key,row in estimates(tag,z):
            dest[key].append(row)
    data={k:pd.DataFrame(v) for k,v in dest.items()}
    t=data['alignment']
    adjust(t)
    sel=t.model.eq('joint')&t.family.notna()&(t.width==6)&t['filter'].eq('edge')
    print(t[sel][['survey','field','test','value','se','stat','adjusted']].to_string(index=False))
    for name,df in data.items():
        write_csv(s.c.OUT/f'moving_{name}.csv',df)


if __name__=='__main__':
    run()
