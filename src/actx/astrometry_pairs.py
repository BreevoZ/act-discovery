"""Z45. Sparse ACT exclusion to eRASS1 pairs and local background apertures."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import astrometry_catalog as a, astrometry_centers as c, geometry as geo,robustness
from .compact import signature,write_csv
from .fetch import ROOT,DERIVED

OUT=ROOT/'results'
BASE=DERIVED/'velocity'/'compact'/'astrometry'
NCTRL=8
FIRST=10.
LIMIT=120.
xyz=robustness.xyz


def positions(ra,dec,shift=FIRST):
    phi=np.arange(NCTRL)*2.*np.pi/NCTRL
    w,n=geo.destination(ra[:,None],dec[:,None],shift,phi)
    return np.column_stack([ra,w]),np.column_stack([dec,n])


def pair(ra,dec,u,v,limit=LIMIT,shift=FIRST):
    W,N=positions(ra,dec,shift)
    orig=cKDTree(xyz(W.ravel(),N.ravel()))
    result=orig.sparse_distance_matrix(cKDTree(xyz(u,v)),2.*np.sin(geo.ARCMIN*limit/120.),
                                  output_type='ndarray')
    order=np.lexsort((result['j'],result['i']))
    i=result['i'][order]
    j=result['j'][order]
    ctr,slot=np.divmod(i,NCTRL+1)
    vec=60.*geo.vector(W[ctr,slot],N[ctr,slot],u[j],v[j])
    length=120.*np.arcsin(.5*result['v'][order])/geo.ARCMIN
    np.testing.assert_allclose(abs(vec),length,rtol=0.,atol=2.e-9)
    if not np.all(abs(vec)<=limit+1.e-8):
        raise ArithmeticError('pair outside aperture')
    return ctr,slot,j,vec


def build(tab,kind):
    values=a.subset()
    ok=values[:,2]==0.
    key=np.flatnonzero(ok)
    if len(key)!=903521:
        raise ValueError('point sample')
    ra,dec,_,score,cts,r,d=values[ok].T
    u,v=(ra,dec) if kind=='corrected' else (r,d)
    if kind not in ['corrected','raw']:
        raise ValueError(kind)
    i,s,j,vec=pair(tab.ra.values,tab.dec.values,u,v)
    return dict(center=i.astype(np.int32),slot=s.astype(np.int8),source=key[j].astype(np.int32),
           west=vec.real,north=vec.imag,cts=cts[j],score=score[j])


def data(tab,kind='corrected',read_only=True):
    path=BASE/(kind+'.npz')
    if read_only and not path.exists():
        raise ValueError('run astrometry_pairs first')
    stamp=signature(Path(__file__),Path(c.__file__),Path(a.__file__),Path(geo.__file__),
            Path(robustness.__file__),a.EXPECTED,tab.component.values,tab.ra.values,tab.dec.values,kind)
    return c.x.pr.cached(path,stamp,lambda:build(tab,kind))


def write(name,frame):
    write_csv(OUT/('astrometry_'+name+'.csv'),frame)


def sample():
    frame,total=c.components()
    t=frame[frame.west].reset_index(drop=True)
    return t,total


def run():
    t,q=sample()
    write('sample',q)
    print(q.to_string(index=False),flush=True)
    out=[]
    labels=t['mask']+'_'+t.group
    for mode in ['corrected','raw']:
        z=data(t,mode,False)
        for name in sorted(set(labels)):
            keep=labels.values==name
            take=keep[z['center']]
            for rad in [20.,30.,40.,60.,120.]:
                within=np.hypot(z['west'],z['north'])<=rad
                k=take&within
                ok=k&(z['slot']==0)
                out.append(dict(mode=mode,group=name,radius=rad,fields=keep.sum(),on=ok.sum(),
                  distinct_fields=np.unique(z['center'][ok]).size,
                  distinct_sources=np.unique(z['source'][ok]).size,
                  control=(k.sum()-ok.sum())/NCTRL))
    table=pd.DataFrame(out)
    print(table[(table.radius==40)&(table['mode']=='corrected')].to_string(index=False))
    write('counts',table)


if __name__=='__main__':
    run()
