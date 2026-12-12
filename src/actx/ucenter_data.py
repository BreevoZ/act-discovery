"""W3b2. Two spectroscopic masks and two sets of directions, with shared membership matrices."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import numpy as np
from .tracer_pair import domain,reweight,anchors,Earlier
from .tracer_sky import points,neighbors,window,RINGS
from .ucenter_kernel import responses,normalize


def setup(a,tag,decorate=None):
    q,c,grid,z0=domain(a,tag)
    if decorate is not None:
        decorate(c,tag)
    index=Earlier()
    index.add('red',c[0])
    keep,_=index.match(c[1])
    c[1]=c[1][keep].reset_index(drop=True)
    _,w,_=reweight(c,grid,z0)
    raw=[g.assign(w=1.) for g in c]
    _,v,_=reweight(raw,grid,z0)
    for g,h,u in zip(c,w,v):
        g['balanced']=h[:,0]
        g['raw']=u[:,0]
    q['anchor']=np.searchsorted(z0,anchors(q.z.values))
    np.testing.assert_equal(z0[q.anchor.values],anchors(q.z.values))
    return q,c,z0


def windows(frame,gals,ring):
    limits=RINGS[ring]
    return [window(neighbors(frame.ra.values,frame.dec.values,d,limits[1]),limits) for d in gals]


def low_count(P):
    return np.minimum(*[np.diff(w.indptr) for w in P])


@dataclass
class Tile:
    """Unnormalized aperture counts and local mark vectors for a geographic cell."""
    block: int
    target: np.ndarray
    anchor: np.ndarray
    opt: list
    sky: list
    X: dict
    valid: dict

    def select(self,minimum,weight='balanced',use_anchor=None):
        sky=low_count(self.sky)>=minimum
        use=self.valid[weight].copy()
        if use_anchor is not None:
            use&=use_anchor
        ok=(low_count(self.opt)>=minimum)&use[self.anchor]
        if sky.sum()<8:
            ok[:]=False
        return ok,sky

    def matrices(self,minimum,weight='balanced',use_anchor=None):
        ok,sky=self.select(minimum,weight,use_anchor)
        if not ok.any():
            return None
        P=[normalize(h[sky]) for h in self.sky]
        F=[normalize(h[ok]) for h in self.opt]
        return P,F,self.X[weight],self.anchor[ok],self.target[ok]


def tiles(q,c,z0,ring='field',nside=256,workers=4):
    labels=np.unique(q.region.values)
    h=points(nside,labels)
    idx=h.groupby('region').indices
    idq=q.groupby('region').indices
    ids=[x.groupby('region').indices for x in c]
    def one(b):
        t=idq[b]
        g=[x.iloc[i[b]] for x,i in zip(c,ids)]
        X={}
        valid={}
        for name in ('balanced','raw'):
            z=[responses(d.z.values,d[name].values,z0) for d in g]
            X[name]=[row[0] for row in z]
            valid[name]=z[0][1]&z[1][1]
            np.testing.assert_allclose(z[0][2],z[1][2],atol=1.e-11)
        sky=windows(h.iloc[idx[b]],g,ring)
        opt=windows(q.iloc[t],g,ring)
        return Tile(b,t,q.anchor.values[t],opt,sky,X,valid)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        return list(pool.map(one,labels))
