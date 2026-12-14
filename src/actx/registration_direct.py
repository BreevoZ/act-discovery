"""Z45c. Check X-ray minus optical residuals without selecting on ACT positions."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import registration_transfer as h,astrometry_stats as m
from .compact import signature

r,p=h.r,h.p
INNER=25.
OFF=2.
TAGS=('lrg','elg')


def xray():
    a=p.a.subset()
    ok=a[:,2]==0.
    b=h.band(a[:,1])
    use=ok&(b>=0)&(b<8)
    ra,dec=a[use,:2].T
    west=p.c.region(ra,dec)[2]
    ids=np.flatnonzero(use)[west]
    return dict(ids=ids,ra=a[ids,0],dec=a[ids,1],raw_a=a[ids,5],raw_d=a[ids,6],
                score=a[ids,3],cts=a[ids,4],band=b[ids])


def near(t):
    """Tag separately after defining the sample. Use all required S and I sites."""
    pts=p.xyz(t['ra'],t['dec'])
    d=[]
    for z in p.c.x.collect(read_only=True):
        k=z['private']>0
        pos=p.c.x.coordinates(z['y'][k]+.5,z['x'][k]+.5)
        chord,_=cKDTree(p.xyz(*pos)).query(pts,workers=2)
        d.append(2.*np.arcsin(chord*.5)/p.geo.ARCMIN)
    return np.min(d,axis=0)<=2.


def around(t,a,mode):
    """Move X-ray center plus controls. West and north are from galaxy to X-ray."""
    tree=cKDTree(p.xyz(a.ra.values,a.dec.values))
    u,v=(t['ra'],t['dec']) if mode=='corrected' else (t['raw_a'],t['raw_d'])
    blocks=[]
    for start in range(0,len(u),40000):
        sl=slice(start,start+40000)
        ra,dec=p.positions(u[sl],v[sl],OFF)
        rows=cKDTree(p.xyz(ra.ravel(),dec.ravel())).sparse_distance_matrix(tree,
          2.*np.sin(p.geo.ARCMIN*INNER/120.),output_type='ndarray')
        k=np.lexsort((rows['j'],rows['i']))
        i,j=rows['i'][k],rows['j'][k]
        point,slot=np.divmod(i,p.NCTRL+1)
        vec=60.*p.geo.vector(a.ra.values[j],a.dec.values[j],ra.ravel()[i],dec.ravel()[i])
        np.testing.assert_allclose(120.*np.arcsin(.5*rows['v'][k])/p.geo.ARCMIN,abs(vec),
                                   atol=2.e-9,rtol=0.)
        blocks.append(dict(center=(point+start).astype(np.int32),slot=slot.astype(np.int8),
            id=a.id.values[j],west=vec.real,north=vec.imag))
    return {k:np.concatenate([v[k] for v in blocks]) for k in blocks[0]}


def pairs(tag,t,mode,tab=None):
    if tag not in TAGS or mode not in ('corrected','raw'):
        raise ValueError('inputs')
    key=signature(Path(__file__),Path(p.__file__),Path(p.geo.__file__),Path(p.c.__file__),
            Path(r.vd.__file__),Path(r.vd.weights.__code__.co_filename),p.a.EXPECTED,
            p.c.x.pr.DATA/'checksums.json',tag,t['ids'],mode)
    dest=p.BASE/('xray_'+tag+'_'+mode+'.npz')
    if not dest.exists() and tab is None:
        raise ValueError('missing pairs')
    z=p.c.x.pr.cached(dest,key,lambda:around(t,tab,mode))
    return dict(z,cts=t['cts'][z['center']])


def report(t,z,overlap,tag,mode,out):
    n=len(t['ids'])
    masks=dict(all=np.ones(n,bool),away=~overlap,near=overlap,bright=t['cts']>=20.)
    reg=m.sky_blocks(t['ra'],t['dec'])
    i=z['center']
    hit=z['slot']==0
    d=np.hypot(z['west'],z['north'])
    for radius in [6.,10.,15.,25.]:
        a=m.moments(z,n,radius)
        for label,mask in masks.items():
            for j in [-1,*range(8)]:
                use=mask if j==-1 else mask&(t['band']==j)
                b,g,x=h.s.counts(reg[use],a[use])
                total=x.sum(axis=0)
                pairs=use[i]&hit&(d<=radius)
                row=dict(tag=tag,position=mode,sample=label,low=-90 if j<0 else h.LABELS[j],
                       radius=radius,fields=use.sum(),blocks=len(b),active=(x[:,1]+x[:,2]>0).sum(),
                       on=total[1],control=total[2],excess=total[3],
                       xray=np.unique(i[pairs]).size,optical=np.unique(z['id'][pairs]).size)
                out['direct_support'].append(row)
                if row['excess']<10. or row['active']<4 or np.max(x[:,3])>=.5*row['excess']:
                    continue
                mean=m.scale(total)
                se=m.jack(mean,m.scale(total-x))
                out['direct'].append(dict(**row,w=mean[5],n=mean[6],w_se=se[5],n_se=se[6],
                        trace=mean[11],trace_se=se[11]))


def run():
    t=xray()
    overlap=near(t)
    print('western X-ray detections',len(overlap),'near sites',overlap.sum(),flush=True)
    out=dict(direct=[],direct_support=[])
    for tag in TAGS:
        p.c.x.pr.check_inputs([tag+'_ngc',tag+'_sgc'])
        a=r.vd.catalog(tag)
        for mode in ['corrected','raw']:
            z=pairs(tag,t,mode,a)
            report(t,z,overlap,tag,mode,out)
            print(tag,mode,len(z['id']),flush=True)
        del a
    for name,data in out.items():
        p.write(name,pd.DataFrame(data))
    q=pd.DataFrame(out['direct'])
    print(q[(q.radius==15.)&(q['sample']=='all')&(q.low==-90)].to_string(index=False))


if __name__=='__main__':
    run()
