"""X2c. Exact multipole contributions to the ACT and PR4 contrasts in each sky cell."""
from time import monotonic
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from scipy.spatial.transform import Rotation
import ducc0
from .planck_io import FOLDER,ROT,coefficients,loc,read_alm,galactic,synth,WORKERS,atomic,OUT
from .planck_maps import filters
from .planck_signs import load,sky_blocks,net,designs,COHORTS,ORDERS,MAPS,BANDS

L=600
FIELDS=[p for k,v in MAPS.items() for p in [k,v]]
ORDER=[(k,o) for k in COHORTS for o in ORDERS]
MODES=FOLDER/'regional_modes.npz'


def rotate(a,cap=L):
    angles=Rotation.from_matrix(ROT.T).as_euler('zyz')
    return ducc0.sht.rotate_alm(a,cap,*angles,nthreads=WORKERS)


def maps(cap=L,which=FIELDS):
    out=[]
    ra=np.linspace(0.,360.,207)
    dec=np.linspace(-89.,89.,len(ra))
    for key in which:
        if key in MAPS:
            ell,h=coefficients(key,cap)
            z=rotate(h,cap)
            np.testing.assert_allclose(synth(z,loc(ra,dec),cap),synth(h,galactic(ra,dec),cap),atol=1.e-9)
        else:
            ell,z=read_alm(key,cap)
        if out:
            np.testing.assert_equal(ell,reference)
        reference=ell
        out.append(z)
    return ell,np.array(out)


def multiplicity(cap=L):
    c=np.full((cap+1)*(cap+2)//2,2.)
    c[:cap+1]=1.
    return c


def adjoint(v,where,cap=L,threads=1):
    return ducc0.sht.adjoint_synthesis_general(map=np.ascontiguousarray(v[None,:]),spin=0,lmax=cap,
                            loc=np.ascontiguousarray(where),epsilon=5.e-10,nthreads=threads)[0]


def contract(u,h,ell,cap=L):
    """Return per-L contributions. h includes real-field multiplicity for m > 0."""
    return np.array([np.bincount(ell,weights=(u.conj()*a).real,minlength=cap+1) for a in h])


def matched(a):
    for sample in COHORTS:
        q=a[(a.cohort==sample)&a.joint].reset_index(drop=True)
        w=np.column_stack([net(d) for tag,d in designs(q)])
        cells=sky_blocks(q.ra.values,q.dec.values)
        where=loc(q.ra.values,q.dec.values)
        yield sample,cells,w,where


def regions(a):
    q=a[a.joint]
    return np.unique(sky_blocks(q.ra.values,q.dec.values))


def run():
    start=monotonic()
    a,_=load()
    blocks=regions(a)
    ell,m=maps()
    h=m*multiplicity()
    table=np.zeros((len(blocks),len(ORDER),len(h),L+1))
    for sample,b,w,where in matched(a):
        def cell(k):
            index=np.flatnonzero(b==blocks[k])
            for j,order in enumerate(ORDERS):
                r=index[w[index,j]!=0.]
                if not len(r):
                    continue
                v=adjoint(w[r,j],where[r])
                table[k,ORDER.index((sample,order))]=contract(v,h,ell)
        with ThreadPoolExecutor(max_workers=WORKERS) as pool:
            list(pool.map(cell,range(len(blocks))))
        print(sample,len(b),round(monotonic()-start,1),flush=True)
    check(blocks,table)
    atomic(MODES,b=blocks,table=table,order=ORDER,fields=FIELDS)


def check(blocks,table):
    raw=pd.read_csv(OUT/'pr4_gap_raw.csv').set_index(['block','sample','ordering'])
    measured=pd.read_csv(OUT/'pr4_gaps.csv').set_index(['sample','ordering','field','band'])
    rows=[]
    for band,t in filters().items():
        if band not in BANDS:
            continue
        r=table@t
        for j,p in enumerate(MAPS):
            col=p+'_gap_'+band
            q=raw[col].unstack(['sample','ordering']).reindex(index=blocks,columns=ORDER).fillna(0.).values
            expected=np.array([measured.loc[(*s,p,band),['planck','act']].values for s in ORDER])
            actual=r[:,:,2*j:2*j+2].sum(axis=0)
            np.testing.assert_allclose(actual,expected,atol=1.e-10)
            np.testing.assert_allclose(r[:,:,2*j]-r[:,:,2*j+1],q,atol=1.e-11)
            rows.append(dict(band=band,field=p,groups=len(blocks),total_error=abs(actual-expected).max(),
                             regional_error=abs(r[:,:,2*j]-r[:,:,2*j+1]-q).max()))
    pd.DataFrame(rows).to_csv(OUT/'pr4_window_check.csv',index=False,float_format='%.8g')


def read():
    with np.load(MODES) as z:
        np.testing.assert_equal(z['order'],np.array(ORDER))
        np.testing.assert_equal(z['fields'],np.array(FIELDS))
        return z['b'],z['table']


def grid():
    ell=np.arange(L+1)
    f=filters()
    out={str(k):f['long']*.5*(1.-np.cos(np.pi*np.clip((k-ell)/50.,0.,1.))) for k in range(150,601,10)}
    np.testing.assert_allclose(f['to400'],out['400'])
    out.update({k:f[k] for k in BANDS if k!='to400'})
    return out


if __name__=='__main__':
    run()
