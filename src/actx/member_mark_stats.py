"""Z34. Joint area derivatives for model tests, survey contributions and pixel error."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import member_mark_fit as a
from .inference import group_sum,holm
from .compact import write_csv

s,f,p=a.s,a.f,a.mp
OUT=s.OUT
CASES,FIELDS=a.CASES,a.FIELDS
PRIMARY=['completeness','neighbors','remainder']
PAIR=[('completeness','U','shuffle'),('neighbors','UN','UF'),('remainder','observed','UN'),
      ('local','U','base'),('companions','UN','U'),('radial_control','UF','U'),
      ('angular_control','UH','U'),('add_all','UNFH','U'),
      ('weight','DIZL','base'),('remove_local','DIZL','DIZ'),('weight_over_u','DIZL','U'),
      ('capped','cap','U'),('companions_weight','WN','DIZL'),
      ('near_controlled','UNFH','U_FH'),('local_controlled','UNFH','NFH'),
      ('interaction','UNFHx','UNFH'),('shuffled','shuffle','base'),
      ('binary_count','UN','Ub'),('shuffle_match','UN','shuffleN')]
TABLES=['audit','design','models','comparison','pixel','budget','coefficient','sensitivity']
TESTMODELS=['base','DIZL','U','N','UN','UF','UNFH','UNFHx','WN','WNFH']


def labels(block):
    for width,off in s.geo.GEO:
        label=s.geo.merge_blocks(block,width,off)
        yield width,off,label


def error(x):
    g=len(x)-1
    se=s.se(x[1:])
    stat=x[0]/se
    return dict(groups=g,value=x[0],se=se,stat=stat,two=2.*student.sf(abs(stat),g-1),
                max_share=np.max(abs(x[1:]))/se)


def rebin(x,group):
    return a.packed(x[0],group_sum(x[1:],group))


def grids(key,rows,block):
    """The native family includes all fields. Larger regions test the two primary products."""
    for width,off,g in labels(block):
        for attrs,raw in rows:
            if width!=6 and not attrs.get('wide',True):
                continue
            q=rebin(raw,g)
            meta={k:v for k,v in attrs.items() if k!='wide'}
            if q.ndim==2:
                q=q[:,None]
            for i in range(q.shape[1]):
                if width!=6 and q.shape[1]>1 and i!=0:
                    continue
                for j,field in enumerate(FIELDS):
                    if width!=6 and field not in s.PRIMARY:
                        continue
                    out=dict(**meta,field=field,width=width,offset=off,**error(q[:,i,j]))
                    if q.shape[1]>1:
                        out['case']=CASES[i]
                    yield key,out


def geometry(ref,z):
    for i,block in enumerate(ref.blocks):
        t=z['checks'][i]
        yield 'audit',dict(block=block,pixels=z['pixels'][i,0],clear=z['pixels'][i,1],
               sources=z['support'][i],checked=int(t[0]),mark_error=t[1],peak_N=t[2],
               forward_error=t[3],max_mark=t[4],projection_error=z['agreement'][i,0],
               gram_error=z['agreement'][i,1],outside_error=z['agreement'][i,2])


def design(key,p,b,d,outside):
    return dict(model=key,outside=int(outside),columns=p.gram.shape[1],
        train_sets=len(b.groups),areas=len(p.block),min_eigen=d['floor'].min(),
        max_eigen=d['ceiling'].max(),max_condition=d['condition'].max())


def models(key,raw,estimate,base,outside):
    q=raw-estimate
    delta=estimate-base
    for i,case in enumerate(CASES):
        for j,field in enumerate(FIELDS):
            x=estimate[:,i,j]
            y=raw[:,i,j]
            inc=delta[:,i,j]
            yield 'models',dict(model=key,outside=int(outside),case=case,field=field,
                  observed=y[0],observed_se=s.se(y[1:]),pred=x[0],pred_se=s.se(x[1:]),
                  change=inc[0],change_se=s.se(inc[1:]),**error(q[:,i,j]))


def coefficients(key,problem):
    gram=problem.gram.sum(axis=0)
    b=np.linalg.solve(gram,problem.xy.sum(axis=0))
    u=np.linalg.solve(gram,problem.xy-problem.gram@b)
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=5.e-8)
    for j,attr in enumerate(a.MODELS[key]):
        v=p.UNIT+j*p.PER
        for z,z0 in enumerate(f.ZS[:-1]):
            for k,r in enumerate(p.EDGES):
                pos=v+z*len(p.EDGES)+k
                for i in [s.FIELDS.index(field) for field in s.PRIMARY]:
                    row=np.r_[b[pos,i],u[:,pos,i]]
                    yield 'coefficient',dict(model=key,attribute=attr,z0=z0,z1=f.ZS[z+1],
                         r0=0. if k==0 else p.EDGES[k-1],r1=r,field=s.FIELDS[i],**error(row))

def differences(block,pred,gain,outside):
    ow=int(outside)
    rows=[]
    pixels=[]
    for name,x,y in PAIR:
        if x not in pred or y not in pred:
            continue
        m=dict(contrast=name,first=x,second=y,outside=ow)
        rows.append((m,pred[x]-pred[y]))
        if x!='observed':
            pixels.append((dict(contrast=name,model=x,reference=y,outside=ow),gain[x]-gain[y]))
    yield from grids('comparison',rows,block)
    for k,raw in gain.items():
        pixels.append((dict(contrast='level',model=k,reference='zero',outside=ow,wide=k in TESTMODELS),raw))
    yield from grids('pixel',pixels,block)
    checks=[]
    for name in TESTMODELS:
        if name not in pred:
            continue
        for u,v in [('mask5','select5'),('strict','main'),('high','low'),('deep','main')]:
            for term,value in [('pred',pred[name]),('remaining',pred['observed']-pred[name])]:
                d=value[:,CASES.index(u)]-value[:,CASES.index(v)]
                checks.append((dict(model=name,first=u,second=v,term=term,outside=ow,wide=False),d))
    yield from grids('sensitivity',checks,block)


def allocations(lib,pred,gain):
    rows=[]
    for k,v in a.attributed(pred).items():
        rows.append((dict(model=a.FULL,term='orders',attribute=k),v))
    for key,parts in a.partition(lib,pred):
        for (attr,term),v in parts.items():
            rows.append((dict(model=key,term=term,attribute=attr,wide=False),v))
        rows.append((dict(model=key,term='total',attribute='joint'),pred[key]-pred['base']))
    yield from grids('budget',rows,lib.ref.blocks)
    loss=[(dict(model=a.FULL,reference='base',contrast='orders_'+k,outside=0),v)
           for k,v in a.attributed(gain).items()]
    yield from grids('pixel',loss,lib.ref.blocks)


def run_set(lib,outside):
    start=monotonic()
    pred={}
    gain={}
    items=a.OUTSIDE if outside else list(a.MODELS)
    for i,key in enumerate(items):
        problem=lib.problem(key)
        sol,d=f.diagnose(problem)
        if not pred:
            pred['observed']=a.observed(d)
        pred[key]=a.vector(d)
        gain[key]=a.saved(d)
        yield 'design',design(key,problem,sol,d,outside)
        yield from models(key,pred['observed'],pred[key],pred['base'],outside)
        if not outside and key in ['U','N','UN','UNFH','DIZL','separate','WN','each_N']:
            yield from coefficients(key,problem)
        if (i+1)%5==0 or i==len(items)-1:
            print('profile',int(outside),i+1,len(items),round(monotonic()-start,1),flush=True)
    yield from differences(lib.ref.blocks,pred,gain,outside)
    if not outside:
        yield from allocations(lib,pred,gain)


def family(t):
    sel=(t['case']=='main')&t.field.isin(s.PRIMARY)&(t.outside==0)&t.contrast.isin(PRIMARY)
    per=t[sel].groupby(['width','offset'])
    if per.ngroups!=len(s.geo.GEO) or not (per.size()==6).all():
        raise ValueError('comparison family')
    t.loc[sel,'holm']=per.two.transform(holm)
    return t[sel&(t.width==6)]


def verify(t):
    original=pd.read_csv(OUT/'member_tests.csv')
    q=original[(original.width==6)&(original.model=='base')].sort_values(['case','field'])
    z=t[(t.model=='base')&(t.outside==0)&(t['case']!='deep')].sort_values(['case','field'])
    np.testing.assert_array_equal(q[['case','field']].values,z[['case','field']].values)
    cols=['observed','observed_se','pred','pred_se','value','se']
    np.testing.assert_allclose(q[cols],z[cols],atol=1.e-10,rtol=1.e-9)


def run():
    ref,z=p.collect()
    arrays={k:[] for k in TABLES}
    for k,r in geometry(ref,z):
        arrays[k].append(r)
    for outside in (False,True):
        for k,r in run_set(a.Library.load(ref,z,outside),outside):
            arrays[k].append(r)
    tables={k:pd.DataFrame(v) for k,v in arrays.items()}
    verify(tables['models'])
    print(family(tables['comparison']).to_string(index=False))
    for k,t in tables.items():
        if not np.isfinite(t.drop(columns=['holm'],errors='ignore').select_dtypes('number').values).all():
            raise ArithmeticError('nonfinite '+k)
        write_csv(OUT/f'member_mark_{k}.csv',t)


if __name__=='__main__':
    run()
