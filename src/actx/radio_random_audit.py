"""Z61. Independent enumeration for randoms and a digest comparison of all parts."""
from contextlib import ExitStack
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from . import radio_random_sums as z,radio_aperture_audit as w
from .microwave_center_rebuild import equal

b,d,p=z.b,z.d,w.p


def inclusion(name,masks):
    keep,_=b.collect(name)
    j=b.CAPS.index(name)
    rng=np.random.default_rng(93724+j)
    with fits.open(z.o.raw(name),memmap=True) as h:
        t=h[1].data
        i=rng.choice(len(t),1024,replace=False)
        ra,dec,y,wt=[t[k][i].astype(float) for k in ['RA','DEC','Z','WEIGHT']]
    if not (keep[i].any() and (~keep[i]).any()):
        raise ValueError('incomplete audit')
    gal=SkyCoord(ra,dec,unit='deg').galactic
    ok=(abs(gal.b.deg)>20.)&(y>=.45)&(y<1.05)&(wt>0.)&(dec>=-34.5)&(dec<23.)
    for j,(key,im) in enumerate(zip(b.LAYERS,masks)):
        wcs=WCS(fits.getheader(z.o.raw(key)))
        radius=16. if j==0 else 3.7
        y0=wcs.world_to_pixel_values(ra,dec)[1]
        ok&=(y0>=2.*radius)&(y0<=im.shape[0]-1.-2.*radius)
        subset=np.flatnonzero(ok)
        for k in range(0,len(subset),100):
            v=subset[k:k+100]
            bad=p.direct(ra[v],dec[v],im,wcs,radius,cover=j==0)[1]
            ok[v[bad]]=False
    np.testing.assert_equal(keep[i],ok)
    return len(i),ok.sum()


def independent(t,cat,masks,maps):
    q=pd.DataFrame(dict(ra=t['ra'],dec=t['dec']))
    pixels=w.pixels(t['ra'],t['dec'],masks,maps)
    x,y=p.positions(q)
    slots=[0,1,5]
    hits=p.scan(x[:,slots].ravel(),y[:,slots].ravel(),cat['ra'],cat['dec'],3.4)
    keys,idx=np.unique(t['group'],return_inverse=True)
    val=np.zeros((len(keys),5,2,4,9))
    for n,a in enumerate(idx):
        for k,(offset,j) in enumerate([(0,0),(0,1),(0,2),(1,1),(2,1)]):
            r=hits[3*n+offset][1]
            cut=d.RADII[j]
            s=(r<=cut).any()
            u=((r>cut)&(r<=np.sqrt(2.)*cut)).any()
            row=np.r_[1.,pixels[n,:,j].ravel()]
            for l,allowed in enumerate([True,not s,not u,not (s or u)]):
                if allowed:
                    val[a,k,0,l]+=row
                    val[a,k,1,l]+=row*t['w'][n]
    return keys,val


def run(rebuild=False):
    b.pr.check_inputs(b.CAPS+b.LAYERS+d.MAPS)
    cat=z.p.raw()
    tree=cKDTree(z.o.rb.xyz(cat['ra'],cat['dec']))
    rows=[]
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for i,name in enumerate(b.CAPS):
            table=z.position(name)
            if rebuild:
                for start,k,path in z.chunks(name):
                    data=z.fetch(name,start,path)
                    fresh=z.compute({key:v[k] for key,v in table.items()},cat,tree,masks,maps)
                    equal(name,str(start),data,fresh)
            else:
                n,ok=inclusion(name,masks)
                rng=np.random.default_rng(373745+i)
                k=rng.choice(len(table['ra']),320,replace=False)
                sub={key:v[k] for key,v in table.items()}
                raw=z.compute(sub,cat,tree,masks,maps)
                grid,totals=independent(sub,cat,masks,maps)
                np.testing.assert_equal(grid,raw['group'])
                np.testing.assert_allclose(totals,raw['sums'],atol=1.e-8,rtol=0.)
                rows.append(dict(cap=name,optical=n,accepted=ok,positions=len(k),regions=len(grid),
                          max_error=abs(totals-raw['sums']).max()))
            del table
    if not rebuild:
        b.write('audit',rows)
        print(rows,flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in ([],['--rebuild']):
        raise ValueError('arguments')
    run(len(sys.argv)==2)
