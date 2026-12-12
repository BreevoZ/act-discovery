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


def test_pair_table_symmetry_and_information():
    from actx.conditional_margin import statistic,anchors
    z=np.array([.6,.6124,.6199,.62,.6399])
    np.testing.assert_allclose(anchors(z),[.61,.61,.61,.63,.63])
    i=np.array([0,1,2])
    j=i+3
    a=np.array([4.,2.,0.,1.,0.,0.])
    r=np.array([6.,7.,0.,1.5,4.,0.])
    d,v=statistic(a,r,i,j)
    h,w=statistic(a,r,j,i)
    np.testing.assert_allclose(d,[0.,8./13.,0.])
    np.testing.assert_allclose(h,-d)
    np.testing.assert_allclose(v,w)
    np.testing.assert_allclose(v[0],.48)
    a[0]*=np.exp(1.e-7)
    p,t=statistic(a,r,i,j)
    np.testing.assert_allclose(p[0]/t[0],1.e-7,atol=1.e-14)


def test_nonlinear_derivative():
    from actx.conditional_margin import statistic,ratio_fit
    rng=np.random.default_rng(2079)
    n=2000
    b=np.arange(n)//40
    i=np.arange(0,n,2)
    j=i+1
    X=rng.uniform(size=(n,4))
    w=rng.uniform(.1,2.,size=len(i))
    a=rng.poisson(3,size=n).astype(float)
    r=rng.poisson(17,size=n).astype(float)
    u,v=statistic(a,r,i,j)
    y=pd.DataFrame(dict(val=u,info=v))
    def eval_at(eps):
        d=Design(b,i,j,w*(1.+eps*(b[i]==7)),X,averages=True,retain=True)
        return ratio_fit(d,y)
    f,g=eval_at(0.)
    h=1.e-4
    deriv=(eval_at(h)[0].norm.val-eval_at(-h)[0].norm.val)/(2.*h)
    np.testing.assert_allclose(deriv,g.loc[7,'val'],atol=1.e-8)
    d=Design(b,i,j,w,X,averages=True,retain=True)
    x=pd.DataFrame(dict(x=a,z=r))
    for average in [True,False]:
        res=d.evaluate(x,average=average)
        G=((x.values[i]+x.values[j])*.5 if average else x.values[i]-x.values[j])
        ref=d.evaluate_pairs(pd.DataFrame(G))
        np.testing.assert_allclose(ref.mean,res.mean,atol=1.e-11)
        np.testing.assert_allclose(ref.scores,res.scores,atol=1.e-11)


def test_sweep_exact_enumeration():
    from actx.conditional_sweep import exact,xyz
    from actx.geometry import ARCMIN
    rng=np.random.default_rng(92845)
    a=np.array([359.9,0.,.16,.41,.5,.78])
    d=np.array([1.,.85,1.1,1.,1.,1.1])
    z=np.array([.46,.56,.565,.6,.64,.83])
    w=rng.uniform(.5,3.,size=6)
    theta=np.array([.03,359.89,.4,.7])
    dec=np.array([1.,1.12,1.04,1.])
    s=np.array([.54,.58,.63,.68])
    X=np.column_stack([xyz(theta,dec),s])
    Y=np.column_stack([xyz(a,d),z,w])
    coeff=rng.uniform(-1.,1.,size=(4,3))
    perm=np.array(list(itertools.permutations(range(len(a))))).T
    res,cov,stats=exact(X,Y,coeff,perm)
    angle=angular_separation(*map(np.deg2rad,[theta[:,None],dec[:,None],a,d]))/ARCMIN
    area=(angle>=8.)&(angle<30.)
    assert stats[0]==area.sum()
    u=abs(s[:,None]-z)/(1.+s[:,None])
    near=((u>=.01)&(u<.05))*w
    far=(u>=.065)*w
    denom=(near+far).sum(axis=1,keepdims=True)
    p=np.divide(near.sum(axis=1,keepdims=True),denom,out=np.zeros_like(denom),where=denom>0.)
    h=near-p*(near+far)
    trial=np.sum(area[:,perm]*h[:,:,None],axis=1).T@coeff
    np.testing.assert_allclose(res[1:],trial,atol=1.e-12)
    np.testing.assert_allclose(res[0],trial[0],atol=1.e-12)
    np.testing.assert_allclose(trial.mean(axis=0),0.,atol=1.e-12)
    np.testing.assert_allclose(cov,np.cov(trial.T,ddof=0),atol=1.e-12)
