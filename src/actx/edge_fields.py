"""W3c. Sweep allowed and excluded pairs and store reduced equations for each cell."""
from time import monotonic
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from .edge_accumulate import native,inputs,accumulate,rejected,reduce_bins,FINE
from .edge_project import EDGES,Projection,vertex_scores,mark_noise
from .ucenter_data import setup,tiles
from .ucenter_kernel import Aperture,centered
from .tracer_pair import optical,atomic,SETS,FOLDER

CHANNELS=[(0,0),(0,1),(1,1)]
GRIDS=dict(main=EDGES,half=np.r_[FINE[(FINE>=3.)&(FINE<=120.)],np.inf],
           six=EDGES[EDGES>=6.],uncut=np.r_[FINE[FINE<3.],EDGES])
METRICS=['rank','condition','iterations','error','edges','rejected','mincount','residual']


def concat(values):
    return {k:np.stack([v[k] for v in values]) for k in values[0]}


def solve_one(first,second,alpha,expect):
    p,x,u=first
    _,y,v=first if second is None else second
    same=second is None
    nz=len(alpha)
    degree,hist=accumulate(first,second,alpha)
    full=hist[:,3].sum()
    np.testing.assert_allclose(full,expect,atol=1.e-9,rtol=2.e-8)
    out=dict(fine=hist,counts=degree.sum(axis=0)//2,discrepancy=full-expect)
    noise=[]
    for j in range(2):
        sl=slice(nz*j,nz*(j+1))
        noise.append(mark_noise(u[:,sl],None if same else v[:,sl],alpha))
    out['noise']=np.asarray(noise)
    cache={}
    for label,grid in GRIDS.items():
        cut=grid[0]
        D,H=reduce_bins(degree,hist,edges=grid)
        if cut not in cache:
            bad=rejected(x,None if same else y,cut)
            z=[]
            for j in range(2):
                sl=slice(nz*j,nz*(j+1))
                z.append(vertex_scores(u[:,sl],None if same else v[:,sl],alpha,bad))
            cache[cut]=bad,np.column_stack(z)
        bad,endpoint=cache[cut]
        L=Projection(D,bad,None if same else len(x))
        score=L.project(H[:,:2],endpoint)
        residual=abs(score.sum(axis=0)).max()/max(1.,abs(score).max())
        if residual>1.e-6:
            raise ValueError('Nonzero projection of constant pair response')
        out[label+'_cov']=L.inv
        out[label+'_gram']=L.G
        out[label+'_score']=score
        out[label+'_mass']=H[:,2]
        out[label+'_diagnostics']=np.array([L.rank,L.condition,L.iterations,L.error,
                   L.count.sum(),bad.shape[0],L.count.min(),residual])
    return out


def process(tile,coordinates):
    f=tile.matrices(10)
    if f is None:
        return None
    P,_,X,index,_=f
    w=np.bincount(index,minlength=X[0].shape[1])/len(index)
    a=[inputs(p,h,x,t) for p,h,x,t in zip(P,coordinates,X,tile.X['raw'])]
    values=[]
    for i,j in CHANNELS:
        z=centered(P[i]@X[i])
        if i==j:
            expect=Aperture.of(P[i]).auto((z*z).mean(axis=0),X[i])@w
        else:
            expect=(z*centered(P[j]@X[j])).mean(axis=0)@w
        values.append(solve_one(a[i],a[j] if i!=j else None,w,expect))
    return dict(block=tile.block,n=len(index),npixel=P[0].shape[0],
                galaxies=[len(x) for x in X],**concat(values))


def archive(tag):
    return FOLDER/f'edge_equations_{tag}.npz'


def run(a,tag,workers=5):
    start=monotonic()
    native()
    q,c,z0=setup(a,tag)
    local=tiles(q,c,z0)
    groups=[f.groupby('region').indices for f in c]
    def one(t):
        return process(t,[f.iloc[i[t.block]] for f,i in zip(c,groups)])
    values=[]
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for i,value in enumerate(pool.map(one,local)):
            if value is not None:
                values.append(value)
            if (i+1)%25==0 or i==0:
                print(tag,i+1,len(values),round(monotonic()-start,1),flush=True)
    v=concat(values)
    atomic(archive(tag),fine_edges=FINE,metrics=METRICS,**{k+'_edges':grid for k,grid in GRIDS.items()},**v)
    print(tag,len(values),round(monotonic()-start,1),abs(v['discrepancy']).max(),flush=True)


if __name__=='__main__':
    a=optical()
    for tag in SETS:
        run(a,tag)
