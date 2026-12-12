"""Q2. Match optical coordinates to DESI and reassign the same angular pairs by central redshift."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .lrg_catalog import catalog,ARCMIN,Sky,coverage,keep
from .lrg_analysis import inputs
from .mark_sample import sample
from .robustness import xyz
from .bridge_measure import atomic
from .fetch import DERIVED
from .angular_analysis import OUT

FILE=DERIVED/'lrg_center.npz'
RADII=[.25,1.,2.]
# Include the entire normalized range. Final column has its upper edge at one.
EDGES=np.r_[-1.,-.14,-.10,-.08,-.06,-.05,-.04,-.03,-.025,-.02,-.015,-.01,-.005,
             -.002,0.,.002,.005,.01,.015,.02,.025,.03,.04,.05,.06,.08,.10,.14,1.]


class Matches:
    def __init__(self,rows):
        self.rows=rows[rows[:,5]==0.,:3].copy()
        self.tree=cKDTree(xyz(self.rows[:,0],self.rows[:,1]))

    def nearest(self,a,delta=0.):
        chord,j=self.tree.query(xyz(a.ra.values+delta,a.dec.values),k=2,workers=4)
        sep=2*np.arcsin(.5*chord)*60./ARCMIN
        return pd.DataFrame(dict(id=a.id.values,d1=sep[:,0],d2=sep[:,1],index=j[:,0],
                                 zs=self.rows[j[:,0],2]))

    @staticmethod
    def inside(m,r):
        return (m.d1.values<r)&(m.d2.values>=r)


def diagnostics(finder,a,sample_name,shifts=(0.,)):
    out=[]
    for dra in shifts:
        m=finder.nearest(a,dra)
        for r in RADII:
            for flag,sub in [('all',np.ones(len(a),bool)),('i',a.source.values==1),('no_i',a.source.values==2)]:
                keep=sub&finder.inside(m,r)
                d=m.d1.values[keep]
                zp,zs=a.z.values[keep],m.zs.values[keep]
                u=(zs-zp)/(1.+zp)
                diff=(zp-zs)/(1.+zs)
                n=len(u)
                stats={}
                if n:
                    stats=dict(sep_med=np.median(d),sep_95=np.quantile(d,.95),error_med=np.median(diff),
                               scatter=1.48*np.median(abs(diff-np.median(diff))),
                               uncentered=1.48*np.median(abs(diff)),
                               frac_25=(abs(u)>=.025).mean(),frac_80=(abs(u)>=.08).mean(),
                               front=(u<-.025).mean(),back=(u>=.025).mean(),z_mean=zp.mean(),zs_mean=zs.mean())
                out.append(dict(sample=sample_name,coverage=flag,shift=dra,radius=r,total=sub.sum(),
                                n=n,rate=n/max(1,sub.sum()),multiple=int(np.sum(sub&(m.d2.values<r))),
                                distinct=len(np.unique(m['index'].values[keep])),**stats))
    return pd.DataFrame(out)


def spectra(a,zs,rows,totals,batch=200000):
    """Signed fine counts around both redshifts. Keep identical ring assignments throughout."""
    angles=np.array([3.,8.,24.])*ARCMIN
    lim=2*np.sin(.5*angles)
    centers=cKDTree(xyz(a.ra.values,a.dec.values))
    m=len(EDGES)-1
    n=len(a)
    out=np.zeros((2,n,2,m,2))
    alpha=totals[0,1]/totals[1,1]
    for j in range(0,len(rows),batch):
        p=rows[j:j+batch]
        p=p[(p[:,5]<2)&(p[:,1]>=a.dec.min()-.401)&(p[:,1]<=a.dec.max()+.401)]
        if not len(p):
            continue
        tab=centers.sparse_distance_matrix(cKDTree(xyz(p[:,0],p[:,1])),lim[-1],output_type='ndarray')
        i,b,d=tab['i'],tab['j'],tab['v']
        good=(d>=lim[0])&(d<lim[2])
        i,b,d=i[good],b[good],d[good]
        p=p[b]
        r=(d>=lim[1]).astype(int)
        tag=p[:,5].astype(int)
        w=p[:,3]*np.where(tag==0,1.,alpha)
        for t,z in enumerate([a.z.values,zs]):
            value=(p[:,2]-z[i])/(1.+z[i])
            s=np.searchsorted(EDGES,value,side='right')-1
            assert s.min(initial=0)>=0 and s.max(initial=0)<m
            k=((2*i+r)*m+s)*2+tag
            out[t].ravel()[:]+=np.bincount(k,weights=w,minlength=out[t].size)
    np.testing.assert_allclose(out[0].sum(axis=2),out[1].sum(axis=2),atol=1.e-10)
    return out


def compare_windows(x0,x1):
    for k in range(5):
        np.testing.assert_allclose(x0[...,k].sum(axis=(3,4)),x1[...,k].sum(axis=(3,4)),atol=1.e-9)


def read(a):
    with np.load(FILE) as z:
        k=z['ix']
        np.testing.assert_equal(z['ids'],a.id.values[k])
        np.testing.assert_equal(z['edges'],EDGES)
        return k,z['nearest'],z['spec'],z['spectra']


def main():
    start=monotonic()
    a,f,x,tot=inputs()
    ok=keep(coverage(x))
    rows=catalog()
    finder=Matches(rows)
    b=a[ok]
    m=finder.nearest(a)
    dev=sample()
    s=dev[(dev.spec==1)&dev.z.between(.4,.7)&dev.mass.between(.7,3.)]
    # Offset by 2 to 8 arcmin in RA to estimate a near-cluster chance correspondence rate.
    shifts=np.r_[0.,np.arange(2.,9.)/60.,-np.arange(2.,9.)/60.]
    audit=pd.concat([diagnostics(finder,b,'photo',shifts),diagnostics(finder,s,'spec')],ignore_index=True)
    audit.to_csv(OUT/'center_matches.csv',index=False,float_format='%.12g')
    print(audit[(audit['shift']==0.)&(audit.radius==1.)].round(6).to_string(index=False),flush=True)
    any_ok=ok&(m.d1.values<2.)
    j=np.flatnonzero(any_ok)
    u=a.iloc[j]
    zs=m.zs.values[j]
    sky=Sky(rows)
    updated=sky.counts(u.assign(z=zs))
    compare_windows(x[j],updated)
    spec=spectra(u,zs,rows,tot)
    atomic(FILE,ids=u.id.values,ix=j,nearest=m.iloc[j][['d1','d2','zs']].values,spec=updated,
           spectra=spec,edges=EDGES)
    print('All angular totals conserved. Runtime',round(monotonic()-start,1))


if __name__=='__main__':
    main()
