import numpy as np
import pytest
from scipy.optimize import minimize
from scipy.special import log_softmax
from actx import microwave_label as m


def fake(seed,n=180):
    rng=np.random.default_rng(seed)
    return dict(image=rng.normal(size=(n,4,2))*m.p.SCALES[None,:,None],
        cosine=rng.uniform(.4,1.,n),orient=rng.choice([-1,1],size=(n,2)),
        label=rng.integers(0,4,n),cell=rng.integers(seed,seed+6,n))


def test_signs_projection_and_count():
    d=fake(50)
    y=d['label']
    x=m.candidates(d)
    for j,sgn in enumerate(m.p.CLASSES):
        expect=(d['image'][:,1]*sgn*d['orient']*np.stack([d['cosine'],
                np.ones_like(y)],axis=1)).sum(axis=1)
        np.testing.assert_allclose(x[1][:,j,3],expect/20.)
        np.testing.assert_allclose(x[2][:,j,4],expect/20.)
    base=m.fit(x[0],y)
    np.testing.assert_allclose(np.exp(m.softmax(x[0],base))[1],np.bincount(y)/len(y))
    with pytest.raises(ValueError):
        m.fit(x[2],y,y!=0)


def test_gradient_hessian_solution_and_held_out_weight():
    d=fake(2)
    x=m.candidates(d)[-1]
    y=d['label']
    w=(y!=9)&(d['cell']!=6)
    b=np.linspace(-.8,.6,x.shape[-1])
    def fun(b):
        return -m.at(log_softmax(x[w]@b,axis=1),y[w]).sum()+.5*(b[3:]@b[3:])
    f,g,h=m.derivatives(x,y,w,b)
    np.testing.assert_allclose(f,fun(b))
    for i,v in enumerate(np.eye(len(b))*1.e-5):
        np.testing.assert_allclose(g[i],(fun(b+v)-fun(b-v))/2.e-5,atol=1.e-7)
        delta=m.derivatives(x,y,w,b+v)[1]-m.derivatives(x,y,w,b-v)[1]
        np.testing.assert_allclose(h[:,i],delta/2.e-5,atol=1.e-7)
    result=m.fit(x,y,w,b)
    check=minimize(fun,b,method='BFGS')
    np.testing.assert_allclose(result,check.x,atol=1.e-6)
    np.testing.assert_allclose(result,m.fit(x[w],y[w]),atol=1.e-8)


def test_joint_geographic_leave_out_and_log_scores():
    a,b=fake(4),fake(8)
    r=m.transfer(a,b)
    for k,c in enumerate(r['cells']):
        d=m.subset(a,a['cell']!=c)
        e=m.subset(b,b['cell']!=c)
        score=[]
        for u,v in zip(m.candidates(d),m.candidates(e),strict=True):
            lp=log_softmax(v@m.fit(u,d['label']),axis=1)
            score.append(lp[np.arange(len(lp)),e['label']].mean()/np.log(2.))
        np.testing.assert_allclose(r['loo'][k],np.subtract(score[-1],score[:2]),atol=1.e-8)
    np.testing.assert_allclose(r['pseudo'].mean(axis=0),r['mean'])
    np.testing.assert_allclose(r['pseudo'].std(axis=0,ddof=1)/np.sqrt(len(r['cells'])),r['error'])
    out=dict(metrics=[],confidence=[],confusion=[])
    m.diagnostics(out,{},b['label'],r['pred'])
    np.testing.assert_allclose(r['mean'],[x['bits']-out['metrics'][-1]['bits'] for x in out['metrics'][:-1]])
    assert np.isclose(out['metrics'][0]['balanced'],.25)
    assert sum(x['count'] for x in out['confidence'])==3*len(b['label'])
