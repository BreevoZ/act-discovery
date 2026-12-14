import itertools
import numpy as np
from actx import microwave_relabel as m


def test_all_binary_label_sets():
    # Four classes in two cells. Include nominally empty corners.
    rng=np.random.default_rng(713)
    sky=np.repeat([0,1],6)
    label=np.tile([0,0,0,1,1,1],2)
    blank=np.array([0,0,1,1,1,0,0,0,0,0,1,1],bool)
    for r in range(4):
        z=rng.normal(size=len(sky))
        num,_=m.direct(sky,label,blank,z)
        z*=np.sign(num)
        for reverse in [False,True]:
            data,ids,curve=m.solve(sky,label,blank,z,reverse)
            idx=np.flatnonzero(blank==reverse)
            best=[]
            kill=len(idx)
            for n in range(len(idx)+1):
                trial=[]
                for flips in itertools.combinations(idx,n):
                    use=blank.copy()
                    use[list(flips)]=~use[list(flips)]
                    v,d=m.direct(sky,label,use,z)
                    trial.append(v)
                    if d==0.:
                        kill=min(kill,n)
                best.append(min(trial))
            expected=np.minimum.accumulate(best)
            np.testing.assert_allclose(curve,expected[:len(curve)],atol=3.e-14)
            assert data['kill']==kill and len(curve)==kill+1
            assert data['flips']==np.flatnonzero(expected<1.e-11)[0]==len(ids)


def test_mark_and_class_reversal():
    rng=np.random.default_rng(8167)
    sky=np.repeat(np.arange(12),24)
    group=rng.integers(2,size=len(sky))
    use=rng.random(len(sky))<.4
    z=rng.normal(size=len(sky))+(group==0)*use*2.
    a,ids,curve=m.solve(sky,group,use,z)
    b,flips,test=m.solve(sky,1-group,use,-z)
    np.testing.assert_allclose(curve,test,atol=1.e-12)
    np.testing.assert_array_equal(np.sort(ids),np.sort(flips))
    assert a['flips']==b['flips']>1
