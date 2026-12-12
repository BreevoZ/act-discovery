"""Empirical effective eRASS1 blur from isolated zero-extent sources on the cluster fields.

This is a local sensitivity model. The stacks include astrometric scatter,
the finite pixel and the source-selection function. They cannot replace a
dedicated instrument calibration.
"""
import numpy as np
import pandas as pd
from scipy.optimize import nnls,brentq
from scipy.spatial import cKDTree
from .points import PATH
from .xray_data import read,wcs
from .measure import read_sample
from .fetch import DERIVED,ROOT
from .geometry import ARCMIN
from .robustness import xyz

EDGES=np.arange(0,241,4.)
SIGMA=np.array([3.,5.,7.,9.,12.,16.,21.,28.,40.,60.,90.])


def stars():
    fields=np.load(PATH)
    pt=fields['source_extent']==0.
    sel=pt&(fields['b1_counts']>=50)&(fields['b1_count_rate']<=8.)
    coords=xyz(fields['ra'],fields['dec'])
    other=cKDTree(coords).query(coords[sel],k=2)[0][:,1]
    ext=cKDTree(coords[~pt]).query(coords[sel])[0]
    ok=(other>2*np.sin(3*ARCMIN/2))&(ext>2*np.sin(7*ARCMIN/2))
    print('Selected',ok.sum(),'isolated of',sel.sum(),'candidates',flush=True)
    return pd.DataFrame({k:fields[k][sel][ok] for k in fields.files})


def extract(a):
    t=stars()
    groups=t.groupby('skyfield_number')
    p=60
    ii,jj=np.meshgrid(np.arange(-p,p+1),np.arange(-p,p+1))
    stats=[]
    recorded=set()
    for tile,b in a.groupby(a.DETUID.str[:11]):
        num=int(tile[5:])
        if num not in groups.groups or num in recorded:
            continue
        recorded.add(num)
        s=groups.get_group(num)
        im,h=read(tile,'Image',b)
        w=wcs(h)
        for tag in ['','_raw']:
            xx,yy=w.world_to_pixel_values(s['ra'+tag].values,s['dec'+tag].values)
            for j,(x,y) in enumerate(zip(xx,yy)):
                if not (p+1<x<im.shape[1]-p-2 and p+1<y<im.shape[0]-p-2):
                    continue
                x0,y0=round(x),round(y)
                data=im[y0+jj,x0+ii]
                dx,dy=(ii+x0-x)*4,(jj+y0-y)*4
                r=np.hypot(dx,dy)
                angle=np.arctan2(dy,dx)
                q=(r/4).astype(int)
                bins=lambda z:np.bincount(q.ravel(),weights=z.ravel(),minlength=len(EDGES))[:len(EDGES)-1]
                stats.append((num,tag,s.b1_counts.iloc[j],s.b1_count_rate.iloc[j],s.index[j],
                              bins(data),bins(np.ones_like(data)),bins(data*np.cos(2*angle)),bins(data*np.sin(2*angle))))
    key=['tile','frame','counts','rate','id','n','area','cos','sin']
    out={k:np.asarray(v) for k,v in zip(key,zip(*stats))}
    np.savez(DERIVED/'point_profiles.npz',**out)
    return out


def model(d,ok):
    n=d['n'][ok]
    wt=np.minimum(1.,300/d['counts'][ok])
    x=wt@n
    area=wt@d['area'][ok]
    # A Gaussian mixture integrated within radial annuli plus a flat background.
    ann=np.pi*np.diff(EDGES**2)
    design=-np.diff(np.exp(-.5*(EDGES[:,None]/SIGMA)**2),axis=0)
    design*=((area*16)/(ann*wt.sum()))[:,None]
    design=np.column_stack((design,area/area.sum()))
    bkg=x[48:].sum()/area[48:].sum()
    expected=x.copy()
    for _ in range(4):
        w=1/np.sqrt(np.maximum(expected,1))
        coeff,_=nnls(design*w[:,None],x*w)
        expected=design@coeff
    frac=coeff[:-1]/coeff[:-1].sum()
    hew=2*brentq(lambda r:np.sum(frac*np.exp(-.5*(r/SIGMA)**2))-.5,0,200)
    def fraction(r):
        return np.sum(frac*(1-np.exp(-.5*(r/SIGMA)**2)))
    flux=wt@n[:,:12].sum(axis=1)
    q=wt@d['cos'][ok,:12].sum(axis=1)/flux
    u=wt@d['sin'][ok,:12].sum(axis=1)/flux
    info=dict(n=ok.sum(),counts=x.sum(),hew=hew,within_45=fraction(45),within_90=fraction(90),
              q=q,u=u,background=bkg,fit_background=coeff[-1]/area.sum())
    profile=pd.DataFrame(dict(lo=EDGES[:-1],hi=EDGES[1:],weighted_count=x,pixels=area,
                              model=expected,background=coeff[-1]*design[:,-1]))
    mix=pd.DataFrame(dict(sigma_arcsec=SIGMA,fraction=frac))
    return info,profile,mix


def main():
    a=read_sample()
    d=extract(a)
    rows,profiles,mixtures=[],[],[]
    for tag,ok in [('catalog',d['frame']==''),('raw',d['frame']=='_raw'),
                   ('bright',(d['frame']=='')&(d['counts']>=200)),
                   ('faint',(d['frame']=='')&(d['counts']<200)),
                   ('slow',(d['frame']=='')&(d['rate']<1.0))]:
        info,profile,mix=model(d,ok)
        rows.append(dict(sample=tag,**info))
        profiles.append(profile.assign(sample=tag))
        mixtures.append(mix.assign(sample=tag))
    for name,t in [('psf',pd.DataFrame(rows)),('psf_profile',pd.concat(profiles)),('psf_mixture',pd.concat(mixtures))]:
        t.to_csv(ROOT/f'results/{name}.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(rows).round(4).to_string(index=False))


if __name__=='__main__':
    main()
