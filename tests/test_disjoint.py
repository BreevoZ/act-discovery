from itertools import combinations,permutations
import numpy as np
from astropy.coordinates import SkyCoord
from actx import disjoint as g

MATCH=[(0,1,2,3),(0,2,1,3),(0,3,1,2)]


def brute(p,v,band):
    """Use only the angularly preferred matching. Then try each cross product."""
    dist=p[:,None].separation(p[None,:]).arcmin
    chord=(2.*np.sin(.5*dist*g.ARCMIN)/g.ARCMIN)**2
    low,high=band
    found={}
    for group in combinations(range(len(p)),4):
        angles=[dist[i,j] for i,j in combinations(group,2)]
        if min(angles)<1.5 or max(angles)>=8.:
            continue
        all_matches=[tuple(group[i] for i in order) for order in MATCH]
        cost=[chord[a,b]+chord[c,d] for a,b,c,d in all_matches]
        win=[m for m,z in zip(all_matches,cost) if z<=min(cost)+1.e-10]
        for a,b,c,d in win:
            for x,y in [(c,d),(d,c)]:
                u=v[a]-v[x]
                w=v[b]-v[y]
                if low<=abs(u)<high and low<=abs(w)<high:
                    idx=tuple(sorted([tuple(sorted([a,x])),tuple(sorted([b,y]))]))
                    t=found.setdefault(idx,np.zeros(2))
                    t[int(u*w<0)]+=1./len(win)
    return found


def calc(p,v,band,batch,workers):
    x=g.q.points(p.ra.deg,p.dec.deg)
    edges=g.graph(x,v,band)
    assert (v[edges[:,1]]>v[edges[:,0]]).all()
    got={}
    for t in g.stream(x,edges,batch=batch,workers=workers):
        np.testing.assert_allclose(np.linalg.norm(t.center,axis=1),1.)
        assert (t.minimum>=1.5).all() and (t.maximum<8.).all()
        for (a,b,c,d),weights in zip(t.row,t.w):
            idx=tuple(sorted([tuple(sorted([a,b])),tuple(sorted([c,d]))]))
            assert idx not in got and len({a,b,c,d})==4
            got[idx]=weights
    return got


def test_enumerate_and_permute():
    rng=np.random.default_rng(6231)
    pos=SkyCoord([.01,214.],[-12.,63.],unit='deg')
    p=pos[np.repeat([0,1],14)].directional_offset_by(rng.uniform(-3.,3.,28),
                           rng.uniform(.0,5.,28)*g.ARCMIN)
    for band in g.WINDOWS.values():
        v=130000.+rng.normal(0.,band[1]*.55,len(p))
        ans=brute(p,v,band)
        assert len(ans)>8
        for step,workers in [(5,1),(200,3)]:
            found=calc(p,v,band,step,workers)
            assert set(ans)==set(found)
            np.testing.assert_array_equal([ans[k] for k in ans],[found[k] for k in ans])
        order=rng.permutation(len(p))
        r=calc(p[order],v[order],band,10,2)
        np.testing.assert_array_equal(np.sum(list(ans.values()),axis=0),np.sum(list(r.values()),axis=0))


def test_signs_ties_and_endpoints():
    p=SkyCoord([-.04,-.04,.04,.04],[.02,-.02,-.02,.02],unit='deg')
    for v,sign in [(np.array([0.,0.,750.,750.]),1),(np.array([0.,750.,0.,750.]),-1)]:
        t=calc(p,v,(750.,2500.),5,1)
        assert len(t)==(2 if sign>0 else 1)
        for a,b in t.values():
            assert a-b==sign
    assert not calc(p,np.array([0.,0.,2500.,2500.]),(750.,2500.),4,2)
    # A spherical square around the pole has two co-minimal pairings.
    square=SkyCoord(np.arange(4)*90.,[89.96]*4,unit='deg')
    v=np.array([0.,0.,900.,900.])
    assert any(abs(k.sum()-.5)<1.e-14 for k in calc(square,v,(750.,2500.),2,1).values())
    for fixed in range(4):
        diff=[]
        v=np.array([0.,250.,1800.,900.])
        for order in permutations(range(4)):
            if order[fixed]!=fixed:
                continue
            t=calc(p,v[list(order)],(750.,2500.),8,1)
            diff.extend(a-b for a,b in t.values())
        assert diff and sum(diff)==0.
