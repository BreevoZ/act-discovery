"""Optically defined unordered pair geometry for the two-center experiment."""
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .surroundings import wh_table
from .robustness import xyz
from .catalog import r500_arcmin
from .fetch import DERIVED,ROOT
from .geometry import vector,destination,ARCMIN
from .measure import sky_blocks
from .cap_mask import good_caps

LIGHT=299792.458


def midpoints(a,d,b,e):
    v=vector(a,d,b,e)
    sep=abs(v)
    ra,dec=destination(a,d,.5*sep,np.angle(v))
    phi=np.angle(vector(ra,dec,b,e))
    return ra,dec,sep,phi


def make(t,imin,imax,dvmax,amin=8.,amax=50.):
    """Select unique pairs in sky and log(1+z) before evaluating mask coverage."""
    ra,dec,z=(t[k].values for k in ['ra','dec','z'])
    pos=xyz(ra,dec)
    v=np.log1p(z)*LIGHT
    scale=2*np.sin(amax*ARCMIN/2)
    # Query as a sphere containing the required transverse/redshift cylinder.
    tree=cKDTree(np.column_stack([pos,(v-v.mean())*(scale/dvmax)]))
    pairs=tree.query_pairs(np.sqrt(2)*scale,output_type='ndarray')
    x,y=pairs.T
    near=(abs(v[x]-v[y])<=dvmax)&(np.sum((pos[x]-pos[y])**2,axis=1)<=scale**2)
    x,y=x[near],y[near]
    j=t.mass.values[x]<t.mass.values[y]
    i,k=np.where(j,y,x),np.where(j,x,y)
    theta=r500_arcmin(z,t.r500.values*1000)
    ra0,dec0,sep,phi=midpoints(ra[i],dec[i],ra[k],dec[k])
    eta=sep/(theta[i]+theta[k])
    sel=(sep>=amin)&(eta>=imin)&(eta<=imax)
    i,k=i[sel],k[sel]
    p=pd.DataFrame(dict(ra=ra0[sel],dec=dec0[sel],sep=sep[sel],phi=phi[sel],eta=eta[sel],
                        dv=v[k]-v[i],z=(z[i]+z[k])/2,ta=theta[i],tb=theta[k]))
    for name,index in [('a',i),('b',k)]:
        for key in ['id','ra','dec','z','spec','mass','richness','Ngal','gamma']:
            p[key+name]=t[key].values[index]
    p['block']=sky_blocks(p.ra.values,p.dec.values)
    return p


def select(spec=True):
    w=wh_table()
    msk=w.dec.between(-65,27)&w.z.between(.08,.7)
    if spec:
        msk&=w.spec==1
    else:
        msk&=(w.spec==0)&(w.mass>=1.)
    t=w[msk]
    print('Eligible',len(t),flush=True)
    p=make(t,1.,6.,12000 if spec else 25000)
    print('Pairs',len(p),flush=True)
    # All maps share this geometric wide mask. Include interpolation padding.
    keep=good_caps('mask',p.ra.values,p.dec.values,1.1*p.sep.values+1.5)
    p=p[keep].sort_values(['ida','idb']).reset_index(drop=True)
    print('Full coverage',len(p),flush=True)
    assert not p.duplicated(['ida','idb']).any()
    return p


def main(spec=True):
    p=select(spec)
    label='spec' if spec else 'photo'
    p.to_csv(DERIVED/f'bridges_{label}.csv',index=False)
    out=[]
    for threshold in [.47,.7,1.,1.25,1.5,2.]:
        for lo,hi in [(0,1500),(1500,3000),(3000,6000),(6000,12000),(12000,25000)]:
            d=p[(p.massb>=threshold)&(abs(p.dv)>=lo)&(abs(p.dv)<hi)]
            if not len(d):
                continue
            out.append(dict(min_mass=threshold,dv_lo=lo,dv_hi=hi,n=len(d),hosts=len(np.unique(np.r_[d.ida,d.idb])),
                            blocks=d.block.nunique(),z=d.z.median(),sep=d.sep.median(),eta=d.eta.median(),
                            short=(d.eta<2).sum(),middle=d.eta.between(2.,4.).sum(),long=(d.eta>4).sum()))
    df=pd.DataFrame(out)
    df.to_csv(ROOT/'results'/f'bridge_counts_{label}.csv',index=False,float_format='%.10g')
    print(df.round(3).to_string(index=False))


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--photo',action='store_true')
    main(not ap.parse_args().photo)
