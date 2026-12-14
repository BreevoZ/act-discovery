from itertools import product

import numpy as np
from actx import microwave_exchange as r


def make(n,z,assign):
    count=n.copy()
    f=n.copy()*2.7
    alt=np.zeros_like(n[:,2:])
    for j,sub in enumerate([~assign,assign]):
        count[0,j+2]=sub.sum()
        f[0,j+2]=z[sub,0].sum(axis=0)
        alt[0,j]=z[sub,1].sum(axis=0)
    return count,f,alt


def test_random_assignment_and_permutation():
    rng=np.random.default_rng(4312)
    x=rng.normal(size=(6,2,2))
    n=np.array([[[18.,21.],[19.,16.],[0.,0.],[0.,0.]]])
    index=np.zeros(6,int)
    for i,key in enumerate(r.MODE):
        p=r.b.ALPHA[key]
        fixed=[]
        weighted=0.
        target=None
        for a in product([False,True],repeat=6):
            k=sum(a)
            assign=np.array(a)
            t,f,v=make(n,x,assign)
            w,y=r.b.local(t,f,v,p)
            weighted+=.2**k*.8**(6-k)*np.stack([w,y])
            if k==2:
                projected=r.projections(t,index,x)[:,i]
                diff=((assign if i==0 else ~assign)-(k/6. if i==0 else 1.-k/6.))@projected
                fixed.append(((y/w).mean(),diff))
                q,g=r.b.local(t,*r.reallocate(t,f,v),p)
                target=(g/q).mean()
        np.testing.assert_allclose(weighted,np.array(r.b.local(t,f,v)),atol=1.e-12)
        vals,diff=np.array(fixed).T
        np.testing.assert_allclose(vals.mean(),target,atol=1.e-12)
        np.testing.assert_allclose(vals-target,diff,atol=1.e-12)


def test_random_reference_sd():
    rng=np.random.default_rng(1121)
    score=rng.normal(size=(6,2))
    x=np.array([1,0,1,1,0,0],bool)
    z=r.permute(np.array([0,0,0,1,1,2]),x,score,2000)
    for j,row in enumerate(z):
        sd=np.std(
            [score[list(a),j].sum()+score[b,j] for a in [(0,2),(0,1),(1,2)] for b in [3,4]])
        np.testing.assert_allclose(row['sd'],sd)
        assert abs(row['empirical_sd']/sd-1.)<.08
