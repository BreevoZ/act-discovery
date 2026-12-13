"""Z23. Aperture correlations and error audits for distant-redshift angular neighbors."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from . import angular_pair as g,patch_velocity as px,shell_data as d
from .compact import signature
from .pair_reference import cached

BASE=d.d.vd.FOLDER/'compact'/'angular_pair'
OUT=d.OUT
CASES=list(g.BANDS)+['strict']
METHODS=['radial','sign']
FIELDS=['B','T','cib4','y4','triple','B_minus_T']
RADII=list(d.RADII[:2])
MOMENTS=['n','pairs','sites','max_degree','mean_theta','mean_gap','exposure','rank','edge_cost',
         'energy','independent_edges','fourth','largest','angular','angular_quadratic','angular_weight',
         'edge_l1','galaxy_l1','injected_sign','injected_abs','injected_z','injected_degree','injected_even',
         'injected_linear','squared_difference','pair_product','pair_power','largest_edge']
CHUNK=6
WORKERS=3


def error_sums(v,power,temperature):
    """Per-term error if the rows (individual galaxies or edges) were independent."""
    t=v[:,None]*temperature
    u=v*power
    return np.stack([(t*t).sum(axis=0),t.T@u,np.full(t.shape[1],u@u)])


def row(q,z,e,a,sky,even,sign):
    r,f=a.r,a.f
    x=e.i
    y=e.j
    dq=q[x]-q[y]
    dt=sky[x]-sky[y]
    t=r@sky
    np.testing.assert_allclose(f@dt,t,atol=1.e-7,rtol=1.e-9)
    np.testing.assert_allclose(f@dq,r@q,atol=1.e-8,rtol=1.e-9)
    # A galaxy signal proportional to q has the prescribed gain.
    choice=np.sign(q)
    if sign:
        np.testing.assert_allclose(r@choice,0.,atol=1.e-7*max(1.,a.exposure))
        np.testing.assert_allclose(r@(.035*q+.05*choice),.035*a.exposure,atol=1.e-8*max(1.,a.exposure))
    w=abs(f)
    values=[len(q),len(x),(e.degree>0).sum(),e.degree.max(),e.theta.sum(),e.gap.sum(),
            a.exposure,a.rank,a.cost_edge,a.cost_endpoint,2.*(f@f),np.sum(r**4),
            abs(r).max(),w@e.theta,w@(e.theta**2),e.h@(e.theta**2),w.sum(),abs(r).sum(),
            r@choice,r@abs(q),r@z,r@np.log1p(e.degree),r@even,r@(choice*abs(q)),
            dq@dq,q[x]@q[y],.5*(q[x]@q[x]+q[y]@q[y]),abs(f).max(initial=0.)]
    if len(values)!=len(MOMENTS) or not np.isfinite(values).all():
        raise ArithmeticError('summary')
    return (np.array(values),t,np.stack([error_sums(r,q,sky),error_sums(f,dq,dt)]))


def solve(tab,q,sky,coords,even,plane,which):
    edges=g.candidates(coords)
    z,radial=g.nuisance(tab,q)
    rows=[]
    weights=[]
    for name in which:
        lo,hi,gap,eta=g.BANDS['primary' if name=='strict' else name]
        e=g.subset(edges,len(tab),lo,hi,gap)
        fits=g.optimize(e,q,z,eta,[radial,z.shape[1]])
        items=[]
        for i,fit in enumerate(fits):
            if fit.exposure<=1.e-9:
                if np.linalg.norm(fit.r)>1.e-5:
                    raise ArithmeticError('inconsistent support')
                fit=fit._replace(r=np.zeros_like(q),f=np.zeros_like(e.h),exposure=0.,
                                 cost_edge=0.,cost_endpoint=0.)
            items.append(row(q,tab.z.values,e,fit,sky,even,i==1))
            weights.append(fit.r)
        rows.append(items)
    info=np.array([[r[0] for r in case] for case in rows])
    total=np.array([[r[1] for r in case] for case in rows])
    errors=np.array([[r[2] for r in case] for case in rows])
    c=np.stack(weights)
    wave=(c@plane).reshape(len(which),2,len(px.WAVE),px.DIRECTIONS,2)
    return dict(info=info,total=total,errors=errors,wave=wave)


def region(b,tab,q,sky):
    x=d.k.coords(tab)
    plane=px.fourier(x[:,:3])
    # Symmetric function of distance from the sign threshold. Fixed for all variants.
    even=np.minimum(q*q,9.)
    parts=[]
    for which,use in [(CASES[:-1],q!=0.),(['strict'],(q!=0.)&tab.strict.to_numpy(bool))]:
        if use.sum()<10:
            raise ValueError('coverage')
        s=solve(tab.iloc[use],q[use],sky[use],x[use],even[use],plane[use],which)
        parts.append(s)
    return dict(block=b,original=q@sky,n=len(q),norm=q@q,
                **{k:np.concatenate([v[k] for v in parts]) for k in parts[0]})


def sky_values(tab):
    black=d.d.bb.read('lrg',tab)
    values=d.d.va.read('lrg',tab)
    y=np.concatenate([black[:,:,None],values],axis=2).transpose(0,2,1)[:,:,:2]
    if y.shape[1]!=5 or not np.isfinite(y).all():
        raise ValueError('sky data')
    c=np.concatenate([y,y[:,0:1]-y[:,1:2]],axis=1)
    return np.ascontiguousarray(c.reshape(len(tab),-1),float)


def collect():
    start=monotonic()
    prior=d.d.load('lrg')
    stamp=signature(Path(__file__),Path(px.__file__),Path(g.__file__),Path(d.__file__),
            Path(d.k.__file__),d.d.key('lrg'),CASES,METHODS,MOMENTS,FIELDS,RADII,
            px.WAVE,px.DIRECTIONS,px.SEED,g.BANDS,g.ARCMIN)
    blocks=prior['block']
    source=None
    results=[]
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        for first in range(0,len(blocks),CHUNK):
            chunk=blocks[first:first+CHUNK]
            def build():
                nonlocal source
                if source is None:
                    tab=d.d.vd.sample('lrg')
                    proxy=d.d.vp.load('lrg',tab)['score'][:,0]
                    source=tab,tab.groupby('block').indices,proxy,sky_values(tab)
                tab,by,q,sky=source
                def call(k):
                    i=by[k]
                    return region(k,tab.iloc[i],q[i],sky[i])
                return d.stack(list(pool.map(call,chunk)))
            part=cached(BASE/f'block_{first:04d}.npz',signature(stamp,chunk),build)
            np.testing.assert_array_equal(part['block'],chunk)
            results.append(part)
            if source is not None:
                print('angular pairs',first+len(chunk),'of',len(blocks),'time',round(monotonic()-start,1),flush=True)
    z={k:np.concatenate([r[k] for r in results]) for k in results[0]}
    np.testing.assert_array_equal(z['n'],prior['n'][0])
    np.testing.assert_allclose(z['norm'],z['n'],atol=1.e-7)
    np.testing.assert_allclose(z['original'].reshape(len(blocks),len(FIELDS),2)[:,:5],
                               prior['sums'][0,:,1,:,:2],atol=1.e-7,rtol=1.e-9)
    a=dict(zip(MOMENTS,z['info'].transpose(3,0,1,2)))
    if (a['exposure'][:,:,1]-a['exposure'][:,:,0]>1.e-7).any():
        raise ArithmeticError('nuisance information')
    np.testing.assert_allclose(a['injected_linear'],a['exposure'],rtol=1.e-9,atol=1.e-8)
    print('primary sites',a['sites'][:,0,0].sum(),'pairs',a['pairs'][:,0,0].sum(),
              'seconds',round(monotonic()-start,1),flush=True)
    return z


if __name__=='__main__':
    collect()
