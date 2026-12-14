import numpy as np
from actx import microwave_label_ablation as m


def test_shared_score_allocates_each_interaction_equally():
    single=np.array([.8,.4,.2,-.1])
    vals=[single[v].sum()+(.3 if {0,1,3}<=set(v) else 0.) for v in list(m.variants())[:16]]
    z=m.increments(np.array([vals]))
    np.testing.assert_allclose(z[0],single+[.1,.1,0.,.1],atol=1.e-12)


def test_differenced_features_use_the_same_units():
    rng=np.random.default_rng(846)
    d=dict(image=rng.normal(size=(7,4,2)),orient=rng.choice([-1,1],size=(7,2)),
           cosine=rng.random(7))
    z=m.form(d)
    np.testing.assert_allclose(z[:,:,:4],m.l.candidates(d)[2][:,:,3:])
    np.testing.assert_allclose(z[:,:,4],z[:,:,2]-z[:,:,0])
    np.testing.assert_allclose(z[:,:,5],z[:,:,3]-z[:,:,0])
