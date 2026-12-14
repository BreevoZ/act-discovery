from itertools import permutations
import numpy as np
from scipy.special import softmax
from actx import microwave_axis as m


def data(n=180):
    rng=np.random.default_rng(874)
    d=dict(image=rng.normal(size=(n,4,4,2)),orient=np.ones((n,2),int),cosine=rng.uniform(.5,1.,n),
           cell=np.arange(n)%6,axis=np.arange(n)%2,hit=np.zeros(n,int),label=rng.integers(0,2,n))
    d['sign']=1-2*d['label']
    return d


def test_projected_log_odds_and_units():
    d=data()
    d['orient'][::3]=-1
    co=np.arange(11)*.1
    freq=m.frequencies(d)
    geo=m.geometry(d)
    gain,base,alt=m.scores(d,geo,co,freq)
    for i,k in enumerate(d['axis']):
        v=d['image'][i,:,:,k]
        z=(v[:,0]-v[:,2])@co[3:7]/2+v[:,1]@co[7:]/20.
        u=z*d['orient'][i,k]*(1 if k==1 else d['cosine'][i])
        assert np.isclose(alt[i,0]-alt[i,1],2*u+freq[k,0]-freq[k,1])
    np.testing.assert_allclose(2.**gain,softmax(alt,axis=1)/np.exp(base))


def test_exhaustive_binary_score_and_varying_dipole_denominator():
    d=data(5)
    d['cell'][:]=d['axis'][:]=0
    d['label'][:]=[0,0,1,1,1]
    d['sign']=1-2*d['label']
    z=m.geometry(d)
    q,_,_=m.scores(d,z,np.arange(11)*.07,np.log(np.full((2,2),.5)))
    obs,draws,sim=m.reference(d,z,q,29999)
    all_values=[]
    for choice in permutations(d['label']):
        sign=1-2*np.array(choice)
        c=sign-sign.mean()
        all_values.append([m.l.at(q,choice).mean(),(c@z[-1])/((c*sign)@d['cosine'])])
    np.testing.assert_allclose(m.pair(obs.mean(axis=0)),all_values[0])
    np.testing.assert_allclose(draws.mean(axis=0),np.mean(all_values,axis=0),atol=.02)
    np.testing.assert_allclose(np.mean(all_values,axis=0)[0],sim['expected'][0])
    np.testing.assert_allclose(draws.max(axis=0),np.max(all_values,axis=0))


def test_refits_exclude_the_same_block_from_each_source():
    d=data()
    a=data(360)
    b=data(150)
    b['label']=np.arange(150)%4
    d['cell']=np.arange(180)%7
    a['cell']=np.arange(360)%9
    r=m.full(b,a,d)
    for k,cell in enumerate(r['cells']):
        u,v,w=[m.l.subset(z,z['cell']!=cell) for z in [b,a,d]]
        co=m.l.fit(m.c.design(u,'difference_T')[-1],u['label'])
        g=m.geometry(w)
        gain=m.scores(w,g,co,m.frequencies(v))[0]
        q,wt=m.signed(w,g,m.strata(w))
        check=m.pair(m.l.at(np.stack([gain,q,wt],axis=-1),w['label']).mean(axis=0))
        np.testing.assert_allclose(check,r['loo'][k],atol=1.e-8)
