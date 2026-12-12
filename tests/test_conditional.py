import itertools
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from actx.balance import Design
from actx.conditional_counts import cell_cdf,angular,U,ANGLES


def test_spectral_cells():
    rng=np.random.default_rng(752)
    q=pd.DataFrame(dict(ra=[359.9,.1,5.,46.,190.],dec=[.3,.55,-70.,89.8,-89.9],
                        z=[.55,.61,.9,.7,.6],region=[1,2,1,3,8]))
    i=rng.integers(len(q),size=2200)
    j=q.iloc[i]
    a=(j.ra.values+rng.normal(size=len(i)))%360.
    d=(j.dec.values+.48*rng.normal(size=len(i))).clip(-89.99,89.99)
    z=rng.uniform(.4,1.15,size=len(j))
    c=pd.DataFrame(dict(ra=a,dec=d,z=z,region=j.region.values))
    w=rng.lognormal(size=(len(c),3))
    y=angular(q,c,w)
    g=cell_cdf(q,c,w)
    u=np.zeros_like(g)
    v=np.zeros_like(y)
    for k,item in q.iterrows():
        keep=c.region.values==item.region
        sep=angular_separation(*map(np.deg2rad,[item.ra,item.dec,a,d]))*10800./np.pi
        angle=np.digitize(sep,ANGLES)
        side=(z>=item.z).astype(int)
        idx=np.digitize(abs(z-item.z)/(1+item.z),U)
        np.add.at(u[k],(idx[keep],side[keep]),w[keep])
        keep&=angle<len(ANGLES)
        np.add.at(v[k],(angle[keep],idx[keep],side[keep]),w[keep])
    np.testing.assert_allclose(u,g,atol=5.e-12)
    np.testing.assert_allclose(v,y,atol=5.e-12)


def test_both_sides_on_edges():
    q=pd.DataFrame(dict(ra=[.6],dec=[-.91],z=[.7],region=[3]))
    red=np.r_[.7,.7-1.7*U,.7+1.7*U]
    c=q.iloc[np.zeros(len(red),int)].assign(z=red)
    w=np.ones((len(c),1))
    x=angular(q,c,w)
    y=cell_cdf(q,c,w)
    np.testing.assert_equal(y,x[:,0])
    np.testing.assert_equal(y[0,0,:,0],[0,1])
    np.testing.assert_equal(y[0,1:,:,0],1.)


def test_symmetric_derivative():
    rng=np.random.default_rng(4290)
    n=600
    b=np.arange(n)//20
    i=np.flatnonzero(np.arange(n)%2==0)
    j=i+1
    x=rng.standard_normal((n,3))
    w=rng.uniform(.2,1.6,size=len(i))
    y=pd.DataFrame(rng.uniform(.2,1.1,size=(n,2))+x[:,:2])
    for X in [x,np.empty((n,0))]:
        g=Design(b,i,j,w,X,averages=True)
        u=g.evaluate(y,average=True)
        np.testing.assert_allclose(u.mean,g.u@((y.values[i]+y.values[j])/2.))
        for k in (5,12):
            h=1.e-4
            vals=[Design(b,i,j,w*(1.+delta*(b[i]==k)),X,averages=True).evaluate(y,average=True).mean
                  for delta in [h,-h]]
            np.testing.assert_allclose((vals[0]-vals[1])/(2.*h),u.scores[k],atol=1.e-8)


def test_conditioned_exchangeability():
    from actx.conditional_analysis import score
    weight=np.array([1.,.5,4.,1.25,2.5,1.])
    mask=np.array([1,1,0,0,0,0])
    miss=np.array([0,0,0,1,1,1])
    out=[]
    # All angles but two are missing. Weights travel with redshift marks.
    for order in itertools.permutations(range(6)):
        s=np.array(order[:2])
        v=score(mask[s]@weight[s],miss[s]@weight[s],mask@weight,miss@weight)
        out.append(v['d'])
    np.testing.assert_allclose(np.mean(out),0.,atol=1.e-14)


def test_normalized_score_derivative():
    from actx.conditional_analysis import score,estimate
    rng=np.random.default_rng(3821)
    b=np.arange(600)//20
    i=np.arange(0,600,2)
    x=rng.standard_normal((600,3))
    w=rng.uniform(.1,2.,size=len(i))
    v=score(rng.poisson(5,size=len(b)),rng.poisson(16,size=len(b)),
            rng.poisson(500,size=len(b)),rng.poisson(1600,size=len(b)))
    def f(o):
        d=Design(b,i,i+1,w*(1.+o*(b[i]==3)),x,averages=True)
        return estimate(d,v)
    r,fields,s=f(0.)
    h=1.e-4
    delta=(f(h)[0]['norm']-f(-h)[0]['norm'])/(2.*h)
    np.testing.assert_allclose(delta,s.norm_score.iloc[3],atol=1.e-8)
    assert abs(r['value']-r['norm']*r['exposure'])<1.e-10
    # A small multiplicative shift in odds should have unit local response after scaling.
    a=np.array([4.,30.])
    c=np.array([7.,14.])
    p=score(a*np.exp(1.e-8),c,a,c)
    np.testing.assert_allclose(p['d']/p['ex'],1.e-8,atol=1.e-15)
