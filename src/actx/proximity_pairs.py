"""W3e. Sweep the two public spectroscopic samples and verify identity of the angular graph."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
from .proximity import native,points,process,INTERVALS,EDGES
from .ucenter_data import setup
from .tracer_pair import SETS,optical,atomic,FOLDER
from .edge_fields import CHANNELS,archive,concat


def path(tag):
    return FOLDER/f'proximity_{tag}.npz'


def measure(c):
    X=[points(d) for d in c]
    return concat([process(X[i],None if i==j else X[j]) for i,j in CHANNELS])


def run(a,tag):
    start=monotonic()
    native()
    q,c,_=setup(a,tag)
    idx=[g.groupby('region').indices for g in c]
    blocks=np.unique(q.region.values)
    def work(b):
        return measure([d.iloc[k[b]] for d,k in zip(c,idx)])
    values=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for k,v in enumerate(pool.map(work,blocks)):
            values.append(v)
            if k==0 or (k+1)%50==0:
                print(tag,k+1,round(monotonic()-start,1),flush=True)
    f=concat(values)
    with np.load(archive(tag)) as h:
        np.testing.assert_equal(h['block'],blocks)
        np.testing.assert_equal(h['main_edges'],EDGES)
        np.testing.assert_equal(f['edges'],h['main_diagnostics'][...,4])
        np.testing.assert_equal(f['rejected'],h['main_diagnostics'][...,5])
        np.testing.assert_allclose(f['gram'],h['main_gram'],atol=1.e-9)
        n=h['n']
    atomic(path(tag),block=blocks,n=n,intervals=np.array(INTERVALS),theta=EDGES,**f)
    print(tag,len(values),round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        run(a,tag)
