"""Z124. Sharper high-degree bounds from positivity of every degree's power."""
import numpy as np
from . import act_filter_tail_bands as c

g,f,k,t,a=c.g,c.f,c.k,c.t,c.a
CELLS=131072
DELTA=[.001,.002,.003,.004,.005,.006,.008,.010,.012,.014,.016,.018,
       .020,.025,.030,.035,.040,.045,.05,.06,.07,.08,.09,.10]


def magnitude(loc,y,cells=CELLS):
    if y.shape!=(len(loc),4) or loc.shape!=(len(y),2) or not np.isfinite(loc).all():
        raise ValueError('geometry')
    out=np.zeros((g.GROUPS,cells,2,g.FIELDS))
    x=np.ascontiguousarray(t.xyz(loc),dtype=float)
    mag=np.ascontiguousarray(abs(y),dtype=float)
    code=g.functions()[0](len(y),x,mag,cells,2,g.GROUPS,g.GROUPS,out)
    if code or not np.isfinite(out).all():
        raise ArithmeticError('absolute moments')
    bins=out[:,:,0,:].sum(axis=0)
    np.testing.assert_allclose(bins.sum(axis=0),mag.sum(axis=0)**2-(mag**2).sum(axis=0),
                               rtol=2.e-11,atol=5.e-12)
    return bins


def endpoints(cells):
    # Slightly enlarge angular cells, and use 2 sin^2(theta/2) near zero.
    edges=np.linspace(0.,np.pi,cells+1)
    left=np.maximum(edges[:-1]-1.e-11,0.)
    right=np.minimum(edges[1:]+1.e-11,np.pi)
    sine=np.sin(np.minimum(left,np.pi-right))
    diff=2.*np.sin(.5*left)**2
    return sine,diff


def averaged(sine,diff,n,delta,lo,hi):
    """Absolute mean prefix kernel over ceil(delta*b) consecutive endpoints.

    The indices before clipping are in [lo*b,hi*b], where b>=n.
    Negative indices give zero. Return in units of b squared.
    """
    if not (0.<delta<.5 and 0.<=lo<=hi and n>0):
        raise ValueError('smoothing range')
    pos=sine>0.
    direct=np.full_like(sine,hi*hi)
    kernel=np.divide(t.KAPPA*np.sqrt(hi),(n*sine)**1.5,out=direct.copy(),where=pos)
    num=3.*np.sqrt(hi)-np.sqrt(lo)
    averaged=np.divide(num,delta*n**2.5*diff*np.sqrt(sine),out=direct.copy(),where=pos&(diff>0.))
    return np.minimum(direct,np.minimum(kernel,averaged))


def uniform(bins,diag,n,delta,fraction=.5):
    if not 0.<fraction<1.:
        raise ValueError('endpoint ratio')
    s,d=endpoints(len(bins))
    def bound(lo,hi):
        return averaged(s,d,n,delta,lo,hi)
    # Enclose A from below, V from above. Keep weights in ascending [A,V,A,V].
    lower=bound(1.-delta,1.)+bound(0.,fraction+delta)
    upper=bound(1.,1.+delta)+bound(0.,fraction)
    err_a=lower@bins[:,::2]/diag[::2]
    err_v=upper@bins[:,1::2]/diag[1::2]
    gap=1.-fraction**2
    widen=(1.+fraction)*delta
    extra=delta**2/3.+delta/(6.*n)
    # Add numerical slack to both off-diagonal contributions.
    loss=(widen+1.001*err_a)/gap
    cost=(widen+extra+1.001*err_v)/gap
    white=diag[1::2]/(k.BASE*diag[::2])
    ratio=np.divide(white*(1.+cost),1.-loss,out=np.full_like(loss,np.inf),where=loss<1.)
    return ratio,loss,cost


def run():
    data=a.collect()
    table=f.pd.read_csv(a.ROOT/'results'/'act_filter_tail_main.csv')
    rows=[]
    top=[]
    for area in f.AREAS:
        loc,y=g.measurements(data,area)
        diag=(y*y).sum(axis=0)
        bins=magnitude(loc,y)
        stats=[]
        for delta in DELTA:
            val,loss,cost=uniform(bins,diag,g.COUNT,delta)
            stats.append(val)
            for i,layer in enumerate(a.MAPS[:2]):
                rows.append(dict(area=area,layer=layer,count=g.COUNT,delta=delta,N=CELLS,
                     worst=val[i],loss=loss[i],cost=cost[i]))
        best=np.argmin(stats,axis=0)
        coarser=bins.reshape(-1,4,g.FIELDS).sum(axis=1)
        for i,j in enumerate(best):
            layer=a.MAPS[i]
            alt=uniform(coarser,diag,g.COUNT,DELTA[j])[0][i]
            ref=table[(table.area==area)&(table.layer==layer)].iloc[0]
            point=stats[j][i]
            if alt<point-2.e-11:
                raise ArithmeticError('non-monotone enclosure')
            top.append(dict(area=area,layer=layer,n=g.COUNT,delta=DELTA[j],
                       analytic=ref['tail'],smooth=point,coarser=alt,
                       finite=ref.finite_stress,white=ref.white,
                       bound=max(ref.white,ref.finite_stress,min(ref['tail'],point))))
            print(top[-1],flush=True)
    a.write('tail_smooth',top)
    a.write('tail_smoothing',rows)


if __name__=='__main__':
    run()
