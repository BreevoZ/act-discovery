"""W3f. Project galaxy pairs on two different graphs, one angular and one radial."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from .dual_radial import BINS,NEAR,REMOTE,TARGET,DISTANT,KEYS,Radial
from .proximity import native,points,accumulate,rejected,Projection
from .edge_classes import FILTERS,SCALES,CHANNELS
from .edge_fields import archive,concat
from .ucenter_data import setup
from .tracer_pair import SETS,optical,atomic,FOLDER

WEIGHTS=['balanced','unit']


def combine(P,Q,hist,U,filters=FILTERS):
    h=P.inv@filters
    if abs(P.G@h-filters).max()>2.e-9:
        raise ValueError('Unsupported angular contrast')
    hist_score=Q.angular(U,hist)
    marginals=Q.vertex(P.bad)
    score=P.project(hist_score,marginals)
    # The two sums are not identical unless the incidence constraint holds.
    error=abs(hist_score.sum(axis=0)-.5*marginals.sum(axis=0)).max()
    if error>1.e-8:
        raise ValueError('Inconsistent radial edge totals')
    var=Q.dim*np.outer(np.sum(filters*h,axis=0),Q.norm.diagonal())
    return Q.dim*(h.T@score),var,[Q.error,Q.band_error,error,Q.iterations]


def process(x,y):
    a=x.copy()
    a[:,5]=1.
    if y is not None:
        b=y.copy()
        b[:,5]=1.
    else:
        b=None
    degree,u,hist,m=accumulate(a,b,cuts=BINS[1:-1],min_z=REMOTE[0])
    bad=rejected(a[:,:3],None if b is None else b[:,:3])
    A=Projection(degree,bad,None if b is None else len(a))
    rows=[]
    for j in range(len(WEIGHTS)):
        values=[]
        for edges,g,U in [(NEAR,TARGET,u),(REMOTE,DISTANT,m)]:
            z=Radial(a[:,3],None if b is None else b[:,3],a[:,4+j],
                     None if b is None else b[:,4+j],edges,g)
            values.append(combine(A,z,hist[...,j],U[...,j]))
        rows.append(dict(signal=np.concatenate([v[0] for v in values],axis=1),
                         variance=np.concatenate([v[1] for v in values],axis=1),
                         diagnostics=np.array([v[2] for v in values])))
    return concat(rows)


def path(tag):
    return FOLDER/f'dualgraph_{tag}.npz'


def run(a,tag):
    start=monotonic()
    native()
    q,c,z0=setup(a,tag)
    idx=[g.groupby('region').indices for g in c]
    blocks=np.unique(q.region.values)
    def work(b):
        pair=[points(d.iloc[k[b]]) for d,k in zip(c,idx)]
        return concat([process(pair[i],None if i==j else pair[j]) for i,j in CHANNELS])
    values=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for k,v in enumerate(pool.map(work,blocks)):
            values.append(v)
            if k==0 or (k+1)%50==0:
                print(tag,k+1,round(monotonic()-start,1),flush=True)
    f=concat(values)
    with np.load(archive(tag)) as prior:
        np.testing.assert_equal(prior['block'],blocks)
        n=prior['n']
    atomic(path(tag),block=blocks,n=n,scales=SCALES,keys=KEYS,weights=WEIGHTS,**f)
    print(tag,len(values),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        run(a,tag)
