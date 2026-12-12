"""X3c. Clearance from excluded PR4 mask pixel centers and uniform map covariances."""
from time import monotonic
import numpy as np
import pandas as pd
from ducc0.healpix import ang2vec
from scipy.spatial import cKDTree
from .planck_io import load_mask,galactic,mask,atomic,FOLDER,OUT,WORKERS
from .planck_window import load,grid,maps
from .planck_power import uniform,filtered

FILE=FOLDER/'holes.npz'
CUTS=[15,30,45,60]
FIELDS=['MV','baseline','curl','diff_f150_f090','TT','PP']
WINDOWS=['long','330','400','480','low','middle']


def indices():
    hp,v=load_mask()
    excluded=np.flatnonzero(~v)
    radius=np.rad2deg(hp.max_pixrad())*60.
    print('excluded',len(excluded),'pixel bound',radius,flush=True)
    return hp,excluded,radius


def query(tree,where):
    v=ang2vec(where,nthreads=WORKERS)
    r=tree.query(v,workers=WORKERS)[0]
    return np.rad2deg(2.*np.arcsin(.5*r))*60.


def distances(a,u):
    hp,ix,r=indices()
    vec=np.ascontiguousarray(hp.pix2vec(ix,nthreads=WORKERS))
    tree=cKDTree(vec,leafsize=32,balanced_tree=False)
    k=galactic(a.ra.values,a.dec.values)
    assert mask(k).all()
    d=query(tree,k)
    pos=galactic(np.rad2deg(u[:,1]),90.-np.rad2deg(u[:,0]))
    v=query(tree,pos)
    # Verify nearest distances by explicit search inside a slightly larger spherical disc.
    for j in np.linspace(0,len(pos)-1,60).astype(int):
        intervals=hp.query_disc(pos[j],np.deg2rad((v[j]+.01)/60.))
        start=np.searchsorted(ix,intervals[:,0])
        end=np.searchsorted(ix,intervals[:,1])
        t=np.concatenate([np.arange(g,h) for g,h in zip(start,end)])
        center=ang2vec(pos[j])
        sep=np.linalg.norm(vec[t]-center,axis=1).min()
        np.testing.assert_allclose(v[j],np.rad2deg(2.*np.arcsin(.5*sep))*60.,atol=1.e-9)
    return d,v,r


def table(Y,d):
    edges=np.array([0.,5.,10.,15.,20.,30.,45.,60.,90.,120.,np.inf])
    rows=[]
    for i,j in zip(edges,edges[1:]):
        k=(d>i)&(d<=j)
        if k.sum()<4:
            continue
        V=Y[k]
        p,a,c,f,t,h=V.T
        C=V.T@V/len(V)
        avg=V.mean(axis=0)
        z=np.sqrt(np.diag(C))
        rows.append(dict(start=i,end=j,n=len(p),lo=d[k].min(),hi=d[k].max(),
            pr4=z[0],act=z[1],curl=z[2],freq=z[3],TT=z[4],PP=z[5],gap=np.sqrt(np.mean((p-a)**2)),
            pr4_mean=avg[0],act_mean=avg[1],gap_mean=avg[0]-avg[1],cross=C[0,1],rho=C[0,1]/(z[0]*z[1]),
            slope=C[0,1]/C[1,1],gap_curl=(C[0,2]-C[1,2])/z[2],gap_freq=(C[0,3]-C[1,3])/z[3]))
    return rows


def read(a):
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        return z['d']


def run():
    start=monotonic()
    a,_=load()
    where,b=uniform()
    d,u,r=distances(a,where)
    atomic(FILE,ids=a.id.values,d=d,positions=where,blocks=b,uniform=u,radius=r)
    print('masks',len(d),np.quantile(d,[0.,.1,.5,.9,1.]),round(monotonic()-start,1),flush=True)
    f=a.assign(distance=d)
    f=f[f.distant|f.joint].copy()
    f['bin']=np.searchsorted(CUTS,f.distance,side='left')
    f.groupby(['cohort','joint','bin']).agg(n=('id','size'),clear60=('inside60','mean'),sample60=('fraction60','mean'),
        distance=('distance','mean'),N=('Ngal','mean'),optical=('logM','mean'),B=('bcg','mean'),
        mean_z=('z','mean')).to_csv(OUT/'pr4_clearance.csv',float_format='%.12g')
    ell,m=maps(which=FIELDS)
    g=grid()
    rows=[]
    for k in WINDOWS:
        v=filtered(ell,m,g[k],where)
        rows.extend(dict(band=k,**e) for e in table(v,u))
    q=pd.DataFrame(rows)
    print(q.query('band=="330"')[['start','end','n','pr4','act','rho','slope','gap_mean']].round(5).to_string(index=False))
    q.to_csv(OUT/'pr4_uniform_edges.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
