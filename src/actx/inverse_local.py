"""Z36b. A geometric control for the projection/fit term of the inverse bias."""
import numpy as np
import pandas as pd
from . import inverse_overlap as a
from .compact import write_csv

s,e,m,c=a.s,a.e,a.m,a.c
mc=e.mc
FIELDS=e.a.s.PRIMARY
TABLES=['local_masks','local_terms','local_test']


def partition(common,train):
    _,far,mixed,_=a.classify(common,train)
    if mixed.any():
        raise ArithmeticError('a mean factor intersects both training and test')
    return far.astype(float)


def folded(mean,far,delta):
    """Change of centering due to optical areas touching training data only."""
    if mean.shape[:2]!=(len(far),delta.shape[-1]) or far.shape[1]!=len(delta):
        raise ValueError('centering shape')
    return -np.einsum('gq,gqi->gi',far@delta,mean)


def correction(census,x,idx,far,delta):
    p,op,beta,adj=census['both']
    mat=(x['matrix']-x['d'])[:,idx][:,:,idx]
    rhs=x['xy'][:,idx]
    proj=(x['kernel']-x['e'])[:,idx]
    u,status=e.solve(p,mat,rhs)
    if u is None:
        raise ArithmeticError('failure in original fit')
    du=u-beta
    reduced=folded(p.mean[:,0],far,delta)
    tr,j=np.unique(p.train,axis=0,return_inverse=True)
    def mix(v):
        return e.f.mix(tr,v)[j.ravel()]
    parts=c.pieces(op,beta,adj,proj-op,mix(mat-p.gram),mix(rhs-p.xy),du)
    parts['center']=mc.score(reduced,du)
    parts['remainder']=parts['center']+parts['inverse']
    parts['removed']=parts['cross']-parts['center']
    parts['far_first']=mc.score(reduced,beta)
    parts['projected']=mc.score(reduced,u)+mc.score(op,du)
    return parts


def analyze(full,draw,summary,center,common,old,model):
    idx=mc.pick(model)
    joint=mc.slim(full,idx)
    far=partition(common,joint.problem.train)
    census=c.exact(joint)
    original=e.population(joint)['both']
    stored=old[old.model.eq(model)&old.adjust.eq('both')]
    check={k:stored.pivot(index=['draw','half'],columns='field',values=k).sort_index()[e.NAMES].values
           for k in ['raw','linear','cross','inverse','nonlinear']}
    rows=[]
    for trial in range(e.d.D):
        signs=draw['t'][:,trial]
        for half in (-1,1):
            delta=signs[:,2]+half*(signs[:,0]+signs[:,1])
            x=e.moments(full,draw,summary,center,trial,half)
            v=correction(census,x,idx,far,delta)
            for label,values in check.items():
                np.testing.assert_allclose(values[len(rows)],v[label],rtol=1.e-9,atol=3.e-12)
            rows.append(v)
            for j,field in enumerate(e.NAMES):
                yield 'local_masks',dict(model=model,field=field,draw=trial,half=half,
                                         **{k:y[j] for k,y in v.items()})
    for key in rows[0]:
        sample=np.stack([v[key] for v in rows]).reshape(e.d.D,2,-1)
        for j,field in enumerate(e.NAMES):
            meta=dict(model=model,term=key,field=field,truth=original[j])
            row=dict(**meta,**s.summarize(sample[:,:,j]))
            yield 'local_terms',row
            if key=='remainder' and field in FIELDS:
                yield 'local_test',s.primary(row)


def run():
    ref,base,corr=m.collect()
    other,draw=e.d.collect()
    np.testing.assert_array_equal(ref.blocks,other.blocks)
    common=a.universe(ref,base)
    tr=e.f.training(ref.blocks,24.)
    original=pd.read_csv(s.OUT/'inverse_overlap.csv')
    pd.testing.assert_frame_equal(original,pd.DataFrame(a.table(ref.blocks,common,tr)),check_dtype=False)
    real=e.t.prepare(ref,base)
    full=mc.combine(real,e.t.injection(real,e.b.templates()))
    center=ref.center[0]@e.d.k.BASIS
    old=pd.read_csv(s.OUT/'inverse_pieces.csv')
    rows={key:[] for key in TABLES}
    for model in mc.MODELS:
        for name,entry in analyze(full,draw,corr,center,common,old,model):
            rows[name].append(entry)
    for key,data in rows.items():
        tab=pd.DataFrame(data)
        if key=='local_test':
            if len(tab)!=4:
                raise ArithmeticError('family size')
            tab['holm']=s.holm(tab.two)
            print(tab.to_string(index=False))
        if not np.isfinite(tab.select_dtypes('number').values).all():
            raise ArithmeticError('finite controls')
        write_csv(s.OUT/('inverse_'+key+'.csv'),tab)


if __name__=='__main__':
    run()
