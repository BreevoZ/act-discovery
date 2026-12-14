import numpy as np
import pandas as pd
from actx import radio_random as r


def test_unequal_random_coverage_drop_incomplete_depth_and_normalize():
    key=np.array([8,9,12,13,14,15])
    w=np.array([2.,4.,3.,2.,5.,6.])
    val=np.arange(6*4*4*2).reshape(6,4,4,2)*.13
    ref=np.ones((5,4,9))
    ref[:,:,0]=np.arange(5)[:,None]+2
    ref[2,3]=0.
    # Omit one group, and drop the third because no joint survivors.
    frame=r.aligned((key,w,val),(key[:5],ref))
    good=np.array([0,1,3,4])
    np.testing.assert_equal(frame.cell,[4,6,7])
    np.testing.assert_equal(frame.mass,[6,2,5])
    np.testing.assert_equal(frame.sums[:,0].sum(axis=0),val[good].sum(axis=0))
    np.testing.assert_allclose(frame.sums[:,1].sum(axis=0),np.sum(w[good]/(good+2.)))
    assert frame.info['lost']==2
    np.testing.assert_allclose(r.convert(frame)[:,2],
        r.convert(frame)[:,0]-r.convert(frame)[:,1],atol=1.e-12)


def test_recover_galaxy_and_paired_change_at_identical_weights():
    rng=np.random.default_rng(618)
    n=880
    q=pd.DataFrame(dict(ra=rng.choice([12.,33.,109.,231.],n),
                  dec=np.full(n,3.),deep=rng.random(n)>.4))
    sky=r.rs.sky_blocks(q.ra.values,q.dec.values)
    a=rng.random(n)<.6
    h=r.g.m.match(sky,[q.deep.values],a,~a)
    u=rng.normal(size=(n,4,2))
    masks=rng.random((2,n))<.25
    group,t=r.g.compare(h,u,*masks)
    key,w,y=r.galaxy(q,group,u)
    den=rng.random((len(key),4,1))+2.
    # Reference has identical weighted means. All residuals vanish.
    ref=np.concatenate([den,den*y.reshape(len(key),4,8)/w[:,None,None]],axis=2)
    frame=r.aligned((key,w,y),(key,ref))
    r.check(group['all'],t,frame)
    np.testing.assert_allclose(r.convert(frame)[:,2],0.,atol=1.e-12)
    v=r.targets(frame)
    np.testing.assert_allclose(v[:,0],r.g.project(t['D_change'][:,:,0,0])[:,3])
    merged=r.aligned((key,w,y),(key,ref),depth=False)
    r.check(group['all'],t,merged)
