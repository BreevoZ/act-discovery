"""Cross-query WH24 in a displaced velocity interval at fixed angular reach."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .bridge_pairs import midpoints,LIGHT
from .bridge_measure import pairs
from .geometry import ARCMIN
from .measure import sky_blocks
from .cap_mask import good_caps
from .catalog import r500_arcmin
from .robustness import xyz
from .surroundings import wh_table
from .fetch import DERIVED

FAR=(24000.,36000.)


def links(t,side=FAR,amax=50.,batch=5000):
    """Index each pair by its lower-redshift member. Require a strictly positive lower bound."""
    lo,hi=side
    if not 0<lo<hi:
        raise ValueError('Positive sideband needed')
    v=LIGHT*np.log1p(t.z.values)
    pos=xyz(t.ra.values,t.dec.values)
    angle=2*np.sin(amax*ARCMIN/2)
    scale=2*angle/(hi-lo)
    coord=np.column_stack([pos,scale*(v-v.mean())])
    tree=cKDTree(coord)
    for begin in range(0,len(v),batch):
        sub=coord[begin:begin+batch].copy()
        sub[:,-1]+=scale*(lo+hi)*.5
        rows=tree.query_ball_point(sub,np.sqrt(2)*angle,workers=4,return_sorted=True)
        i=begin+np.repeat(np.arange(len(rows)),list(map(len,rows)))
        j=np.concatenate(rows).astype(int)
        dv=v[j]-v[i]
        ok=(dv>=lo)&(dv<hi)&(np.sum((pos[i]-pos[j])**2,axis=1)<=angle**2)
        yield i[ok],j[ok]


def acceptable(p):
    return (p.eta.values>=3)&(p.eta.values<=6)&(np.maximum(p.ta,p.tb).values<=.2*p.sep.values)


def geometry(t,side=FAR):
    v=LIGHT*np.log1p(t.z.values)
    theta=r500_arcmin(t.z.values,t.r500.values*1000)
    out=[]
    for x,y in links(t,side):
        change=t.mass.values[x]<t.mass.values[y]
        i,k=np.where(change,y,x),np.where(change,x,y)
        ra,dec,sep,phi=midpoints(t.ra.values[i],t.dec.values[i],t.ra.values[k],t.dec.values[k])
        p=pd.DataFrame(dict(ra=ra,dec=dec,sep=sep,phi=phi,eta=sep/(theta[i]+theta[k]),
                            dv=v[k]-v[i],z=.5*(t.z.values[i]+t.z.values[k]),ta=theta[i],tb=theta[k]))
        use=acceptable(p)&(sep>=8.)
        p=p[use].copy()
        for tag,idx in [('a',i[use]),('b',k[use])]:
            for col in ['id','ra','dec','z','spec','mass','richness','Ngal','gamma']:
                p[col+tag]=t[col].values[idx]
        out.append(p)
    p=pd.concat(out,ignore_index=True)
    p['block']=sky_blocks(p.ra.values,p.dec.values)
    return p


def main():
    p=pairs()
    p=p[acceptable(p)&((abs(p.dv.values)<1500.)|(abs(p.dv.values)>=6000.))]
    w=wh_table()
    t=w[w.dec.between(-65,27)&w.z.between(.08,.7)&(w.spec==1)]
    other=geometry(t)
    print('Far before mask',len(other),flush=True)
    m=good_caps('mask',other.ra.values,other.dec.values,1.1*other.sep.values+1.5)
    q=pd.concat([p,other[m].sort_values(['ida','idb'])],ignore_index=True)
    assert not q.duplicated(['ida','idb']).any() and acceptable(q).all()
    print('Original sample',len(p),'farther',m.sum(),'combined',len(q),flush=True)
    q.to_csv(DERIVED/'bridges_outer.csv',index=False)


if __name__=='__main__':
    main()
