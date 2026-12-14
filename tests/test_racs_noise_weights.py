import numpy as np
from actx import racs_noise_weights as w


def test_serpentine_training_matches_original_coefficient_path():
    rng=np.random.default_rng(11978)
    n=480
    x=np.log(rng.uniform(20.,140.,n))
    y=x+rng.normal(-.15,.15,n)
    vals=np.column_stack([x,y,x+rng.normal(0.,.022,n),y+rng.normal(0.,.023,n)])
    obs=rng.integers(2,size=n).astype(float)
    north=np.arange(n)<400
    grid=np.array([(a,b) for a in [-.5,0.,.5,1.,1.5] for b in [0.,1.,1.25]])
    weights,energy=w.lattice(vals[north],obs[north],grid,check=True)
    mat=[]
    p,q,t,u=vals.T
    for a,b in grid:
        f=np.exp(t)**(1.-a)*np.exp(p)**a
        m=np.exp(u)**(1.-b)*np.exp(q)**b
        mat.append(w.u.a.base(f,np.log(m/f)/w.u.a.L))
    _,_,j,z,_=w.t.learn(mat+mat[:2],obs,north,~north,grid)
    np.testing.assert_allclose(energy,j,atol=1.e-10,rtol=0.)
    np.testing.assert_allclose(z[:,1],weights,atol=1.e-11,rtol=0.)
