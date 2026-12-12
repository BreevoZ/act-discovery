"""Protocol F. Spherical companion reflections with common masks and radial compensation."""
import argparse
import numpy as np
import pandas as pd
from .fetch import DERIVED
from .surroundings import wh_table,pairs,bin_weights
from .geometry import destination,vector
from .catalog import r500_arcmin
from .measure import R,mask_extrema,sky_blocks,ring_data,annulus

RADII=[(.3,.8),(1.1,1.6)]


def reflected(a,d,ra,dec):
    """Continue the shortest great circle A→B by the same distance to A'."""
    v=vector(ra,dec,a,d)
    mirror=destination(ra,dec,abs(v),np.angle(-v))
    return *mirror,np.angle(vector(*mirror,ra,dec))


def anchors(w):
    ok=(w.z>=.08)&(w.z<.55)&(w.mass>=1.5)&w.dec.between(-65,30)
    a=w.loc[ok].copy()
    a['theta']=r500_arcmin(a.z.values,1000*a.r500.values)
    a=a[a.theta.between(2.5,10.)].copy()
    print('Radius cut',len(a),flush=True)
    a=a[mask_extrema('mask',a.ra.values,a.dec.values,2*a.theta.values)[:,0]>.99].copy()
    a['block']=sky_blocks(a.ra.values,a.dec.values)
    a['source_row']=a.index
    return a.reset_index(drop=True)


def select():
    w=wh_table()
    a=anchors(w)
    print('Accepted anchors',len(a),flush=True)
    b=a.rename(columns={'ra':'RA_XFIT','dec':'DEC_XFIT','z':'BEST_Z'})
    p=pairs(b,w,2.5,5.)
    p=p[abs(p.dz)<.08].copy()
    j=p.host.values
    m=p.companion.values
    p['host_id']=a.id.values[j]
    p['companion_id']=w.id.values[m]
    p['mass_ratio']=w.mass.values[m]/a.mass.values[j]
    p['neighbor_z']=w.z.values[m]
    p['neighbor_r500']=w.r500.values[m]
    p['neighbor_ra']=w.ra.values[m]
    p['neighbor_dec']=w.dec.values[m]
    p['theta']=a.theta.values[j]
    p['ra'],p['dec'],p['angle']=reflected(a.ra.values[j],a.dec.values[j],w.ra.values[m],w.dec.values[m])
    print('Redshift-limited pairs',len(p),flush=True)
    clean=mask_extrema('mask',p.ra.values,p.dec.values,2*p.theta.values)[:,0]>.99
    p=p[clean].reset_index(drop=True)
    print('Good reflections',len(p),'redshift categories',[int(x.sum()) for x in bin_weights(p.dz.values)[:3]],flush=True)
    a.to_csv(DERIVED/'anchors.csv',index=False)
    p.to_csv(DERIVED/'reflected_pairs.csv',index=False)
    return a,p


def read():
    return tuple(pd.read_csv(DERIVED/x,float_precision='round_trip') for x in ['anchors.csv','reflected_pairs.csv'])


def coefficient(m):
    def avg(lo,hi):
        r=R[(R>=lo)&(R<hi)]
        return np.average(r**m,weights=r)
    return avg(*RADII[0])/avg(*RADII[1])


def measure(a,key):
    out=[]
    for j in range(0,len(a),384):
        s=a.iloc[j:j+384]
        c=ring_data(key,s.ra,s.dec,s.theta,maximum=4)
        out.append(np.stack([annulus(c,lo,hi) for lo,hi in RADII+[(1.6,2.)]],axis=1))
        if j%9600==0:
            print(key,j,'/',len(a),flush=True)
    vals=np.concatenate(out)
    assert np.isfinite(vals).all()
    return vals


def save(a,p,key):
    host=measure(a,key)
    mirror=measure(p,key)
    np.savez(DERIVED/f'pair_{key}.npz',host=host,mirror=mirror,id=a.id.values,
             host_id=p.host_id.values,companion_id=p.companion_id.values)


def load(a,p,key):
    d=np.load(DERIVED/f'pair_{key}.npz')
    assert np.array_equal(a.id,d['id']) and np.array_equal(p.host_id,d['host_id'])
    assert np.array_equal(p.companion_id,d['companion_id'])
    return d['host'],d['mirror']


def statistic(p,host,mirror,m,mode='double'):
    """Complex oriented component per ordered pair."""
    x=host[p.host.values,:,m]*np.exp(-1j*m*p.phi.values[:,None])
    y=mirror[:,:,m]*np.exp(-1j*m*p.angle.values[:,None])
    z={'double':x-y,'host':x,'mirror':y,'inner':x-y,'inner_host':x,'inner_mirror':y,'outer':x-y}[mode]
    if mode.startswith('inner'):
        return z[:,0]
    if mode=='outer':
        return z[:,1]
    return z[:,0]-coefficient(m)*z[:,1]


if __name__=='__main__':
    q=argparse.ArgumentParser(description=__doc__)
    q.add_argument('--select',action='store_true')
    q.add_argument('keys',nargs='*')
    args=q.parse_args()
    a,p=select() if args.select else read()
    for key in args.keys:
        save(a,p,key)
