import numpy as np
import pytest
from actx import microwave_geography as g


def model(key):
    rng=np.random.default_rng(10445)
    size=500
    u=rng.uniform(-60.,300. if key=='x' else 20.,size)
    s=rng.choice([-1,1],size=size)
    signed=(u>6.)&(u<191.) if key=='x' else u< -4.
    y=rng.normal(0.,.6,size)+s*(1.+signed)-3.*signed
    cell=rng.integers(0,49,size=size)
    return u,s,y,cell


@pytest.mark.parametrize('key',['x','y'])
def test_step_and_leave_one_out_against_direct_fit(key):
    u,s,y,cell=model(key)
    cost,fold,cuts,z=g.crossvalidate(u,s,y,cell,key)
    for k in [0,3]:
        keep=np.ones(len(y),bool) if k==0 else cell!=np.unique(cell)[k-1]
        x,t,v,c=[a[keep] for a in [u,s,y,cell]]
        sweep,_,where,_=g.crossvalidate(x,t,v,c,key,False)
        np.testing.assert_allclose(sweep[0],cost[k],atol=1.e-10)
        for name,design in g.design(x,t,key).items():
            loss=np.zeros(len(v))
            for i in range(g.K):
                hold=g.fold_ids(c)==i
                fit=np.linalg.lstsq(design[~hold],v[~hold],rcond=None)[0]
                loss[hold]=(design[hold]@fit-v[hold])**2
            np.testing.assert_allclose(loss.mean(),cost[k,g.MODELS.index(name)],atol=1.e-10)
        step=0.
        for i,(lo,hi) in enumerate(where):
            hold=g.fold_ids(c)==i
            col=((x>=lo)&(x<hi)).astype(int)
            category=2*col+(t>0)
            for r in range(4):
                mu=v[~hold&(category==r)].mean()
                step+=np.sum((v[hold&(category==r)]-mu)**2)
        np.testing.assert_allclose(step/len(v),cost[k,-1],atol=1.e-10)
    assert cost[0,-1]<cost[0,0]
    assert cost[0,2]<cost[0,1]


@pytest.mark.parametrize('key',['x','y'])
def test_integer_edges(key):
    # Include the boundary in the increasing-coordinate side.
    x=np.tile(np.arange(-50.,260. if key=='x' else 16.),2)
    s=np.repeat([-1,1],len(x)//2)
    y=np.where(((x>=7.)&(x<191.)) if key=='x' else (x< -4.),8.,-3.)+s
    grid=g.sorted_sums(x,s,y,np.zeros(len(x),int),key)
    err,where=g.step_error(grid,grid,key)
    np.testing.assert_allclose(err,0.)
    np.testing.assert_equal(where[0],[7,191] if key=='x' else [-90,-4])
