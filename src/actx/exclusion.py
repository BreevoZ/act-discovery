"""L. Audit angular and redshift exclusion in the released optical catalog."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .catalog import r500_arcmin
from .surroundings import wh_table
from .geometry import ARCMIN,vector
from .robustness import xyz
from .bridge_measure import atomic
from .fetch import DERIVED,ROOT

QMAX=3.
VMAX=2.


def half_width(z):
    return np.where(z<=.7,.04*(1+z),.15*z-.037)


def arcmin_mpc(z):
    """Scale at all distinct redshifts, no numerical cosmology interpolation."""
    u,idx=np.unique(z,return_inverse=True)
    return r500_arcmin(u,1000.)[idx]


def bound(z,radius):
    """Assign a pair to its larger physical radius. Enlarge the search for mean-z distances."""
    # Given |z_i-z_j| < VMAX * half_width(zbar), lower-bound zbar.
    k=VMAX/2
    a=(z-.04*k)/(1+.04*k)
    b=(z+.037*k)/(1+.15*k)
    lo=np.maximum((z+z.min())*.5,np.minimum(a,b))
    # The minimum D_A in this interval occurs at an endpoint.
    angle=np.maximum(arcmin_mpc(lo),r500_arcmin(z.max(),1000.))
    return QMAX*radius*angle*1.000001


def find(w,batch=40000):
    start=monotonic()
    a,d,z,r=[w[k].values for k in ('ra','dec','z','r500')]
    pos=xyz(a,d)
    tree=cKDTree(pos)
    limit=bound(z,r)
    parts=[]
    for begin in range(0,len(w),batch):
        sl=slice(begin,begin+batch)
        rows=tree.query_ball_point(pos[sl],2*np.sin(.5*limit[sl]*ARCMIN),workers=4,return_sorted=True)
        i=begin+np.repeat(np.arange(len(rows)),list(map(len,rows)))
        j=np.concatenate(rows)
        ok=(r[i]>r[j])|((r[i]==r[j])&(i>j))
        i,j=i[ok],j[ok]
        mid=(z[i]+z[j])*.5
        v=abs(z[i]-z[j])/half_width(mid)
        use=v<=VMAX
        i,j,v,mid=i[use],j[use],v[use],mid[use]
        sep=abs(vector(a[i],d[i],a[j],d[j]))
        q=sep/(r[i]*arcmin_mpc(mid))
        use=q<=QMAX
        parts.append(pd.DataFrame(dict(i=i[use],j=j[use],q=q[use],v=v[use],sep=sep[use])))
        if begin%(batch*10)==0:
            print('Rows',begin+len(rows),'of',len(w),'seconds',round(monotonic()-start,1),flush=True)
    p=pd.concat(parts,ignore_index=True)
    assert not p.duplicated(['i','j']).any()
    return p


def read(w):
    with np.load(DERIVED/'wh_window.npz') as z:
        assert np.array_equal(z['ids'],w.id.values)
        return pd.DataFrame({k:z[k] for k in ['i','j','sep','q','v']})


def main():
    w=wh_table()
    p=find(w)
    atomic(DERIVED/'wh_window.npz',ids=w.id.values,**{k:p[k].values for k in p})
    i,j=p.i.values,p.j.values
    crossed=abs(w.ra.values[i]-w.ra.values[j])>180.
    n=w.spec.values[i]+w.spec.values[j]
    print('total',len(p),'seam',crossed.sum())
    for x,y in [(1.48,1.49),(1.5,1.5),(1.5,1.49),(1.48,1.50)]:
        mask=(p.q<x)&(p.v<y)
        print('cuts',x,y,'inside',mask.sum(),'seam',(mask&crossed).sum())
        print(pd.crosstab(n[mask],crossed[mask]).to_string())
    print('non-seam inside',p[(p.q<1.48)&(p.v<1.49)&~crossed].head().to_string(index=False))


if __name__=='__main__':
    main()
