"""Projection diagnostics and shared-endpoint flags for WH24 pair fields."""
from collections import Counter
import argparse
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .measure import read_sample
from .surroundings import wh_table
from .catalog import table
from .cap_mask import good_caps
from .robustness import xyz
from .bridge_measure import pairs
from .bridge_pairs import LIGHT
from .geometry import ARCMIN,vector
from .fetch import DERIVED


def unique_indices(p,seed=47924,separate=False):
    """One seeded greedy disjoint-endpoint matching. Geometry only."""
    rng=np.random.default_rng(seed)
    seen=set()
    use=np.zeros(len(p),bool)
    for i in rng.permutation(len(p)):
        label=int(abs(p.dv.iat[i])<1500.) if separate else 0
        a,b=(p.ida.iat[i],label),(p.idb.iat[i],label)
        if a in seen or b in seen:
            continue
        seen.add(a)
        seen.add(b)
        use[i]=True
    return use


def incident_counts(p):
    ids=np.r_[p.ida.values,p.idb.values]
    c=np.bincount(ids)
    return c[p.ida.values],c[p.idb.values]


def act_objects(p):
    with table('act') as t:
        a,d,sig,z=[t[k].astype(float) for k in ('RADeg','decDeg','fixed_SNR','redshift')]
    tree=cKDTree(xyz(a,d))
    r=np.full(len(p),np.inf)
    vmax=np.zeros(len(p))
    closest=np.empty(len(p),int)
    for j in range(0,len(p),2048):
        sl=slice(j,j+2048)
        dra,dec=p.ra.values[sl],p.dec.values[sl]
        pos=xyz(dra,dec)
        offset,idx=tree.query(pos)
        closest[sl]=idx
        r[sl]=2*np.arcsin(offset/2)/ARCMIN/p.sep.values[sl]
        ids=tree.query_ball_point(pos,2*np.sin(p.sep.values[sl]*ARCMIN/2))
        start=np.arange(len(p))[sl]
        for i,k in zip(start,ids):
            if k:
                vmax[i]=max(sig[k])
    return dict(act_mid=r,act_z=z[closest],act_sig=sig[closest],act_max=vmax)


def third_sources(p,w,label):
    """All third WH24 detections inside one full pair separation. Keep identifiers."""
    t=cKDTree(xyz(w.ra.values,w.dec.values))
    out=[]
    for start in range(0,len(p),3000):
        b=p.iloc[start:start+3000]
        sep=b.sep.values
        rr=t.query_ball_point(xyz(b.ra.values,b.dec.values),2*np.sin(.5*sep*ARCMIN))
        host=np.repeat(np.arange(len(b)),list(map(len,rr)))
        j=np.concatenate(rr).astype(np.int32)
        k=w.id.values[j]
        good=(k!=b.ida.values[host])&(k!=b.idb.values[host])
        host,j=host[good],j[good]
        v=vector(b.ra.values[host],b.dec.values[host],w.ra.values[j],w.dec.values[j])
        coord=v*np.exp(-1j*b.phi.values[host])/sep[host]
        out.append(((host+start).astype(np.int32),j,coord.astype(np.complex64)))
    i,j,xy=(np.concatenate(z) for z in zip(*out))
    np.savez(DERIVED/f'thirds_{label}.npz',pair=i,wh=j,xy=xy,id=w.id.values[j].astype(np.int32),
             ida=p.ida.values,idb=p.idb.values)
    return i,j,xy


def load_thirds(p,w,label):
    s=np.load(DERIVED/f'thirds_{label}.npz')
    assert np.array_equal(p.ida,s['ida']) and np.array_equal(p.idb,s['idb'])
    assert np.array_equal(s['id'],w.id.values[s['wh']])
    return s['pair'],s['wh'],s['xy']


def nearest(i,r,sel,n):
    d=np.full(n,np.inf)
    np.minimum.at(d,i[sel],r[sel])
    return d


def tags(p,w,i,j,xy):
    """Use closest redshift to either endpoint to treat projected and near pairs comparably."""
    z=np.log1p(w.z.values[j])
    dz=np.minimum(abs(z-np.log1p(p.za.values[i])),abs(z-np.log1p(p.zb.values[i])))
    spec=w.spec.values[j]==1
    assoc=dz<np.where(spec,1500/LIGHT,.025)
    r=abs(xy)
    m=w.mass.values[j]
    d=dict()
    for name,mask in [('any',np.ones(len(r),bool)),('heavy',m>=1.5),('near',assoc),
                      ('near_spec',assoc&spec),('near_heavy',assoc&(m>=1.5)),
                      ('background',dz>.06)]:
        d[name]=nearest(i,r,mask,len(p))
        d[name+'_spine']=np.bincount(i[mask&(abs(xy.real)<.30)&(abs(xy.imag)<.12)],minlength=len(p))
        d[name+'_off']=np.bincount(i[mask&(abs(xy.imag)<.30)&(abs(xy.real)<.12)],minlength=len(p))
    return d


def main(label,reuse):
    p=pairs(label)
    w=wh_table()
    z=load_thirds(p,w,label) if reuse else third_sources(p,w,label)
    print('Third catalog entries',len(z[0]),'pairs',len(p),flush=True)
    q=tags(p,w,*z)
    q.update(act_objects(p))
    print('ACT positions complete',flush=True)
    for k in ['sources','inpaint']:
        q[k]=good_caps(k,p.ra.values,p.dec.values,p.sep.values+.5)
        print(k,'clear',q[k].sum(),flush=True)
    ix=(abs(p.dv.values)<1500.)|(abs(p.dv.values)>=6000.)
    ix&=p.eta.values<=4
    q['disjoint']=np.zeros(len(p),bool)
    q['disjoint'][ix]=unique_indices(p[ix])
    da,db=incident_counts(p[ix])
    q['degree']=np.zeros(len(p),int)
    q['degree'][ix]=da+db-1
    meta=pd.DataFrame(dict(ida=p.ida,idb=p.idb,**q))
    meta.to_csv(DERIVED/f'bridge_{label}_tags.csv',index=False)
    print('Disjoint pairs',q['disjoint'].sum(),flush=True)


def read(p,label='spec'):
    m=pd.read_csv(DERIVED/f'bridge_{label}_tags.csv')
    assert np.array_equal(p.ida,m.ida) and np.array_equal(p.idb,m.idb)
    return m


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--label',choices=['spec','photo'],default='spec')
    parser.add_argument('--reuse',action='store_true')
    args=parser.parse_args()
    main(args.label,args.reuse)
