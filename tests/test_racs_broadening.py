import numpy as np
import pytest
from actx import racs_broadening as f


def test_non_gaussian_control_and_single_added_shift():
    t=f.MODES[None,:]
    c=(.76*np.exp(-.5*(.028*t)**2)+.24*np.exp(-.5*(.15*t)**2))**2
    z=c*np.exp(1j*t*.03-.5*(.13*t)**2)
    curves,q=f.diagnostics(dict(base=c,real=z.real,imag=z.imag,event=abs(z)**2/c))
    assert abs(q['curvature'][0])<1.e-13
    np.testing.assert_allclose(curves['closure'],0.,atol=1.e-14)
    np.testing.assert_allclose(curves['phase'],.03*t,atol=1.e-13)
    assert f.gaussian(q['r8'][0])==pytest.approx(.13)


@pytest.mark.parametrize('p,s',[(.2,.15),(.85,.115),(.42,.22),(.97,.045)])
def test_recover_two_scales(p,s):
    u=f.model(p,s)
    assert u[f.H]>u[f.L]**4
    a,b=f.mixture(u[f.L],u[f.H])
    np.testing.assert_allclose((a,b),(p,s),atol=1.e-12)


def test_boundaries():
    with pytest.raises(ValueError):
        f.gaussian(1.2)
    for low,high in [(.8,.2),(.7,.8),(1.,.9),(.5,.5),(.8,.8**4)]:
        with pytest.raises(ValueError):
            f.mixture(low,high)
    z=np.full((1,len(f.MODES)),.7)
    c=z.copy()
    c[0,f.H]=.1
    d,a=f.diagnostics(dict(base=c,real=z,imag=z))
    assert np.isnan(a['curvature'][0]) and np.isfinite(a['r8'][0])
    assert f.intervals(np.array([1.,1.,np.nan,2.]))=={'valid':0}


def test_unbiased_control_pairs():
    import pandas as pd
    x=np.array([.05,.3,-.05,.1,-.2,.04])
    y=[1,1,0,0,0,0]
    w=pd.DataFrame(dict(ra=5.,p_field=1,tile=1,F=42.,lr=x,y=y,code=0))
    z=f.b.build(w)
    c=f.phases(z,True)
    for j,t in enumerate(f.MODES):
        a,b=np.exp(1j*t*x[:2]),np.exp(1j*t*x[2:])
        cc=(abs(b.sum())**2-4.)/12.
        np.testing.assert_allclose(c['base'][0,j],cc,atol=1.e-14)
        assert c['real'][0,j]+1j*c['imag'][0,j]==pytest.approx(a.mean()*b.mean().conjugate())
        assert c['event'][0,j]==pytest.approx(np.cos((x[1]-x[0])*t))

from actx import racs_broadening_sim as sim,racs_broadening_transfer as tr


def test_clipped_and_tail_distances():
    x=np.array([.0,.035,.12,.20,.33,.45])
    a=np.array([.1,.1,.15,.25,.2,.2])
    p=.61
    s=.15
    z=tr.predict((a,x),p,s)
    rng=np.random.default_rng(90110)
    draws=rng.choice(x,p=a,size=500000)
    draws+=rng.normal(size=len(draws))*s*(rng.random(len(draws))<p)
    d=abs(draws)
    np.testing.assert_allclose(z,[d.mean(),(d>.2).mean(),np.minimum(d,.1).mean()],atol=.0012)
    np.testing.assert_allclose(tr.predict((a,x),1.,0.),[a@x,a@(x>.2),a@np.minimum(x,.1)])
    r=tr.predict((a,x),1.,s)[0]
    assert tr.fit_mean((a,x),r)[1]==pytest.approx(s)


def test_simulation_phase_agreement():
    import pandas as pd
    rng=np.random.default_rng(509)
    n=90
    a=np.arange(n)//9
    w=pd.DataFrame(dict(ra=a*18.,p_field=a,tile=a,F=55.,lr=rng.normal(size=n)*.07,
                   y=(np.arange(n)%3==0).astype(int),code=0))
    z=f.b.build(w)
    st=f.diagnostics(f.fold(f.phases(z),z.mass))[1]
    pr=sim.calculate(z,w.lr.values[None,:])
    np.testing.assert_allclose(pr[0],[st[k][0] for k in ['r8','r16','curvature']],atol=1.e-13)
    for case in sim.CASES:
        x=sim.simulate(z,.5,.10,311,case,79)
        assert x.shape==(79,3)
    with pytest.raises(ValueError):
        sim.simulate(z,.5,.1,311,'missing',10)
