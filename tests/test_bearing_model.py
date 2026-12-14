import numpy as np
from actx import bearing_model as b

x,m=b.x,b.m


def test_split():
    rng=np.random.default_rng(840526)
    p=7
    for f in [0,1,3]:
        z=rng.normal(size=(p,x.S,len(m.NAMES),len(m.WIN),m.COUNT_START+3))
        name=b.t.FIELDS[f]
        q=b.effects(b.compress(z))
        for proj in ['same','coupling']:
            for eff in ['zero','moved','extra']:
                label=proj+'_'+eff
                for design in ['main','local']:
                    expect=m.measure(z,design,name,proj,eff)
                    np.testing.assert_allclose(q[(slice(None),)+b.test_index(name,design,label)],
                                             expect,atol=2.e-14)


def fake(n=11):
    rng=np.random.default_rng(72981)
    shape=(n,x.S,3)
    z=rng.uniform(2.,4.,size=shape)
    h=rng.normal(size=shape+(2,3))
    c=rng.normal(size=shape+(2,3))
    parts=rng.normal(size=shape+(x.F,x.RINGS,5,1+2*x.S))
    def project(k):
        return np.stack([np.stack([x.project(np.stack([q,q]))[0] for q in parts[:,:,:,k,j]])
                         for j in range(x.RINGS)])
    compressed=np.stack([project(k) for k in range(x.F)],axis=-1)
    comp=np.moveaxis(np.moveaxis(compressed,0,3),-1,3)
    combined=parts.sum(axis=4)
    data=[]
    for j in range(2):
        keep=np.r_[0,1+np.arange(x.S)+j*x.S]
        raw=combined[...,keep]
        data.append((z,h,np.swapaxes(raw[...,:3,:],-1,-2),np.moveaxis(raw[...,3:,:],-2,-3),c))
    return data,comp


def test_radial_reconstruction():
    data,sep=fake()
    b.validate(data,sep,b.baseline(data),b.angular(data,sep))


def test_pair_sum():
    rng=np.random.default_rng(39372)
    n=45
    w=rng.normal(size=(n,2,x.S,3))
    z=rng.normal(size=(n,5))
    t=rng.normal(size=(n,1+2*x.S))
    calc=x.combine(w,z,t)
    ref=np.einsum('naud,ni,nj->audij',w,z,t)
    np.testing.assert_allclose(calc,ref,atol=2.e-14)
