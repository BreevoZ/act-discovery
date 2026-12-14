"""Z106. Single Gaussian RACS-low1 positions and transported axes, before other surveys."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord
from . import racs_data as r,racs_pair_axes as a
from .compact import ROOT,write_csv

SETS=['main','eight','moderate','bright','strong','wide','long','all_shapes','faint_north',
      'faint_south','galactic_north','galactic_south','no_gap','long_gap','single','ten_twenty']


def write(key,rows):
    write_csv(ROOT/'results'/('racs_tile_'+key+'.csv'),pd.DataFrame(rows))


def population():
    tree,v=r.reference()
    pos=r.o.rb.xyz(v['ra'],v['dec'])
    if np.any(v['peak']<=0.) or np.any(v['minor']<=0.) or np.any(v['noise']<=0.):
        raise ValueError('invalid peak, axis or noise')
    near=r.d.arcsec(tree.query(pos,k=2,workers=3)[0][:,1])
    lat=SkyCoord(v['ra'],v['dec'],unit='deg').galactic.b.deg
    tab=pd.DataFrame(v)
    tab['near']=near
    tab['lat']=lat
    tab['ratio']=tab.flux/tab.peak
    tab['snr']=tab.peak/tab.noise
    tab['elong']=np.log(tab.major/tab.minor)
    tab['ell']=np.tanh(tab.elong)
    if (not tab.id.is_unique or len(tab)!=244887 or not np.isfinite(tab.elong).all()
            or (tab.elong<0.).any() or not np.isfinite(tab.pa).all()):
        raise ValueError('catalog')
    return tab


def select(z,case):
    if case not in SETS:
        raise ValueError('case')
    lo,hi={'eight':(8.,10.),'moderate':(15.,30.),'bright':(30.,100.),
           'strong':(100.,300.),'ten_twenty':(10.,20.)}.get(case,(10.,15.))
    f=z.flux.between(lo,hi,inclusive='left')
    sky=z.dec.between(-55.,-25.,inclusive='left')&(abs(z.lat)>20.)
    if case=='faint_north':
        sky&=z.dec>=-40.
    if case=='faint_south':
        sky&=z.dec< -40.
    if case=='galactic_north':
        sky&=z.lat>20.
    if case=='galactic_south':
        sky&=z.lat< -20.
    gap={'no_gap':0.,'long_gap':180.}.get(case,90.)
    shape=z.ratio<1.12
    if case=='wide':
        shape=z.ratio>=1.12
    if case=='long':
        shape=z.ratio>=1.35
    if case=='all_shapes':
        shape=z.ratio>0.
    keep=sky&f&(z.n==1)&(z.near>gap)&shape
    if case=='single':
        keep&=z.single
    return z[keep].reset_index(drop=True)


def _bearing(x,y,u,v):
    da=np.deg2rad(u-x)
    b0,b1=np.deg2rad(y),np.deg2rad(v)
    north=np.cos(b0)*np.sin(b1)-np.sin(b0)*np.cos(b1)*np.cos(da)
    east=np.cos(b1)*np.sin(da)
    return np.arctan2(east,north)


@dataclass
class Pairs:
    i: np.ndarray
    j: np.ndarray
    sep: np.ndarray
    alpha: np.ndarray
    beta: np.ndarray

    def subset(self,g):
        return Pairs(*(x[g] for x in (self.i,self.j,self.sep,self.alpha,self.beta)))

    def directed(self):
        return Pairs(np.r_[self.i,self.j],np.r_[self.j,self.i],np.tile(self.sep,2),
                     np.r_[self.alpha,self.beta],np.r_[self.beta,self.alpha])

    def frame(self):
        return np.exp(2.j*(self.alpha-self.beta))

    def relative(self,axis):
        return self.frame()*axis[self.i].conj()*axis[self.j]


def pairs(w,lo=.2,hi=1.2):
    """Unique unordered pairs with angular separation in [lo,hi) degrees."""
    ra=w.ra.values
    dec=w.dec.values
    xyz=r.o.rb.xyz(ra,dec)
    tree=cKDTree(xyz)
    limit=2.*np.sin(np.deg2rad(hi)*.5)
    count=tree.count_neighbors(tree,limit)
    if count>12_000_000:
        raise MemoryError('use smaller sections or streaming')
    i,j=tree.query_pairs(limit,output_type='ndarray').astype(np.int32).T
    if 2*len(i)+len(w)!=count or not (i<j).all():
        raise ArithmeticError('pair uniqueness')
    sep=r.d.arcsec(np.linalg.norm(xyz[i]-xyz[j],axis=1))/3600.
    use=(sep>=lo)&(sep<hi)
    i,j,sep=i[use],j[use],sep[use]
    point=np.array([_bearing(ra[k],dec[k],ra[l],dec[l]) for k,l in [(i,j),(j,i)]])
    return Pairs(i,j,sep,*point)


def check(w,p):
    """Validate bearings including both edges of the annulus and RA wrap."""
    rng=np.random.default_rng(6283025)
    if not len(p.i):
        raise ValueError('empty separation range')
    ra,dec=w.ra.values,w.dec.values
    k=np.unique(np.r_[rng.integers(len(p.i),size=512),np.argsort(p.sep)[:16],
                      np.argsort(-p.sep)[:16],np.argsort(-abs(ra[p.i]-ra[p.j]))[:16]])
    v=p.subset(k)
    x,y=[SkyCoord(ra[j],dec[j],unit='deg') for j in [v.i,v.j]]
    sep=abs(x.separation(y).deg-v.sep).max()
    frame=np.exp(2.j*(x.position_angle(y)-y.position_angle(x)).rad)
    exact=a.transport(ra[v.i],dec[v.i],ra[v.j],dec[v.j])
    ang=max(abs(frame-v.frame()).max(),abs(exact-v.frame()).max())
    if max(sep,ang)>1.e-10:
        raise ValueError('geometry mismatch')
    return len(k),sep,ang


def describe(z,case):
    w=select(z,case)
    row=dict(case=case,n=len(w),tiles=w.tile.nunique(),min_deg=w.dec.min(),max_deg=w.dec.max(),
             median_snr=w.snr.median(),median_size=w.ratio.median(),median_elong=w.elong.median(),
             min_gap=w.near.min(),lowest=w.flux.min(),highest=w.flux.max())
    if case in ['main','eight','moderate','bright','strong','wide','long','all_shapes']:
        p=pairs(w)
        if not len(p.i):
            return row
        n,sep,ang=check(w,p)
        same=w.tile.values[p.i]==w.tile.values[p.j]
        row.update(pairs=len(same),within=same.sum(),between=(~same).sum(),
                   checked=n,degree_error=sep,transport_error=ang)
    return row


def run():
    z=population()
    main=select(z,'main')
    if not (main.flux<15.).all() or (main.near<=90.).any():
        raise ValueError('disjoint primary selection')
    rows=[describe(z,case) for case in SETS]
    write('sample',rows)
    print(rows[0])


if __name__=='__main__':
    run()
