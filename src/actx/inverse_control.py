"""Z36. Specify a zero-mean control for measuring bias in a finite set of masks."""
import numpy as np
import pandas as pd
from . import inverse_stats as stats
from .compact import write_csv

e,m,mc=stats.e,stats.m,stats.mc
f=e.f
TABLES=['remainder','control','pieces']


def exact(j):
    """Each inverse and projection is evaluated at its known census expectation."""
    p=j.problem
    base=p.kernel[:,0]
    repeat=(j.raw-j.cov.sum(axis=1))[:,0].sum(axis=1)
    result={}
    for name,(g,k) in e.MODES.items():
        q=p if g else j.adjust(.5)
        op=base if k else base+repeat
        sol=f.fit(q)
        # Remote Gram and adjoint are both symmetric in the two template indices.
        adj=sol.solve(op[:,:,None])[:,:,0]
        result[name]=q,op,sol.beta,adj
    return result


def pieces(op,beta,adj,dk,dg,db,du):
    """All arguments follow the test patch order, including remote training inputs."""
    screen=db-dg@beta
    linear=mc.score(dk,beta)+mc.score(adj,screen)
    cross=mc.score(dk,du)
    inverse=-mc.score(adj,dg@du)
    raw=mc.score(op+dk,beta+du)-mc.score(op,beta)
    np.testing.assert_allclose(linear+cross+inverse,raw,atol=2.e-11,rtol=5.e-10)
    return dict(linear=linear,cross=cross,inverse=inverse,
                nonlinear=inverse+cross,raw=raw)


def measure(census,x,idx,name):
    g,k=e.MODES[name]
    p,op,beta,adj=census[name]
    mat=(x['matrix']-g*x['d'])[:,idx][:,:,idx]
    proj=(x['kernel']-k*x['e'])[:,idx]
    rhs=x['xy'][:,idx]
    u,status=e.solve(p,mat,rhs)
    if u is None:
        return None
    tr,j=np.unique(p.train,axis=0,return_inverse=True)
    def remote(y):
        return f.mix(tr,y)[j.ravel()]
    return pieces(op,beta,adj,proj-op,remote(mat-p.gram),remote(rhs-p.xy),u-beta)


def one_model(full,draw,corr,center,key,old):
    idx=mc.pick(key)
    joint=mc.slim(full,idx)
    census=exact(joint)
    theory=e.population(joint)
    active={name:[] for name in e.MODES}
    for i in range(e.d.D):
        for q in [-1,1]:
            x=e.moments(full,draw,corr,center,i,q)
            for name in e.MODES:
                comp=measure(census,x,idx,name)
                active[name].append(comp)
    for name,cases in active.items():
        previous=old[(old.model==key)&(old.adjust==name)]
        if any(v is None for v in cases):
            assert previous.value.isna().any()
            continue
        table=previous.pivot(index=['draw','half'],columns='field',values='value')
        actual=table.sort_index()[e.NAMES].values
        packed={k:np.stack([v[k] for v in cases]) for k in cases[0]}
        np.testing.assert_allclose(actual-theory[name],packed['raw'],atol=5.e-11)
        for j,field in enumerate(e.NAMES):
            meta=dict(model=key,adjust=name,field=field)
            parts={k:v[:,j].reshape(e.d.D,2) for k,v in packed.items()}
            for i,v in enumerate(cases):
                yield 'pieces',dict(**meta,draw=i//2,half=2*(i%2)-1,**{k:y[j] for k,y in v.items()})
            for term,y in parts.items():
                stat=stats.summarize(y)
                yield 'remainder',dict(**meta,term=term,**stat)
                if name=='both' and term=='nonlinear' and field in e.a.s.PRIMARY:
                    yield 'control',stats.primary(dict(**meta,**stat,truth=theory['both'][j]))


def run():
    ref,base,corr=m.collect()
    other,draw=e.d.collect()
    np.testing.assert_array_equal(ref.blocks,other.blocks)
    real=e.t.prepare(ref,base)
    full=mc.combine(real,e.t.injection(real,e.b.templates()))
    center=ref.center[0]@e.d.k.BASIS
    old=pd.read_csv(stats.OUT/'inverse_masks.csv')
    rows={key:[] for key in TABLES}
    for model in mc.MODELS:
        for key,v in one_model(full,draw,corr,center,model,old):
            rows[key].append(v)
    for key,entries in rows.items():
        table=pd.DataFrame(entries)
        if table.empty:
            print('No available control',key)
            continue
        if key=='control':
            if len(table)==4:
                table['holm']=stats.holm(table.two)
            print(table.to_string(index=False))
        if not np.isfinite(table.select_dtypes('number').values).all():
            raise ArithmeticError('invalid numerical comparison')
        write_csv(stats.OUT/('inverse_'+key+'.csv'),table)


if __name__=='__main__':
    run()
