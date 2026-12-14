"""Z62b. Native ACT apertures and radio indicators at constant cluster radius."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import radio_cluster as c, radio_random_sums as z
from .compact import signature,write_csv

o,d,p,b,rs=c.o,c.d,c.p,z.b,c.rs
SLOTS=16
DELTA=2.*np.pi*(np.arange(SLOTS)+.5)/SLOTS
PATH=d.BASE/'rotation.npz'


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_rotation_'+key+'.csv'),pd.DataFrame(rows))


def anchors(q,s):
    west,x,a,pair=c.proximity(q,s)
    erass,act=c.clusters()
    rows=[]
    for label,t,cl in [('X',x,erass),('ACT',a,act)]:
        idx=np.flatnonzero((t.sep<=10.)&((label=='ACT')|west))
        i=t.row[idx]
        rows.append(pd.DataFrame(dict(catalog=label,anchor=idx,west=west[idx],
            ra=q.ra.values[idx],dec=q.dec.values[idx],center=i,
            cra=cl.ra[i],cdec=cl.dec[i],r=t.sep[idx],dz=t.dz[idx],
            other=pair.sep[i]<=5. if label=='X' else False,act10=a.sep[idx]<=10.,
            mutual=s['central_flux'][idx]>0.,tile=q.tile.values[idx])))
    t=pd.concat(rows,ignore_index=True)
    t['block']=rs.sky_blocks(t.cra.values,t.cdec.values)
    if t.duplicated(['catalog','anchor']).any():
        raise ValueError('duplicate anchor')
    return t


def samples(t):
    a=t.catalog.values=='ACT'
    w=t.west.values
    both=t.other.values
    return {'east':a&~w,'west':a&w,'ACT':a,'X_in':~a,'X_both':~a&both,
          'X_only':~a&~both,'X_strict':~a&~both&~t.act10.values}


def rotate(t):
    center=t.cra.values,t.cdec.values
    v=o.geo.vector(*center,t.ra.values,t.dec.values)
    np.testing.assert_allclose(abs(v),t.r.values,rtol=0.,atol=1.e-8)
    phi=np.angle(v)[:,None]+DELTA
    r,f=(x[:,None] for x in center)
    ra,dec=o.geo.destination(r,f,abs(v)[:,None],phi)
    np.testing.assert_allclose(o.geo.vector(r,f,ra,dec),v[:,None]*np.exp(1j*DELTA),
                               rtol=0.,atol=1.e-8)
    return ra.ravel(),dec.ravel()


def eligibility(ra,dec):
    j=np.flatnonzero((dec>=-34.5)&(dec<23.))
    pieces=[]
    for start in range(0,len(j),200000):
        i=j[start:start+200000]
        lat=o.SkyCoord(ra[i],dec[i],unit='deg').galactic.b.deg
        pieces.append(i[abs(lat)>20.])
    j=np.concatenate(pieces)
    j=j[np.argsort(dec[j],kind='stable')]
    flow=[len(ra),len(j)]
    for name,r in zip(b.LAYERS,b.RADIUS,strict=True):
        hdr,prefix=o.vd.grid(name)
        j=j[o.pc.caps(prefix,hdr,ra[j],dec[j],r)]
        del prefix
        flow.append(len(j))
        print(name,len(j),flush=True)
    return j,np.array(flow)


def build(t):
    o.pr.check_inputs(b.LAYERS+d.MAPS)
    ra,dec=rotate(t)
    idx,flow=eligibility(ra,dec)
    cat=p.raw()
    tree=cKDTree(o.rb.xyz(cat['ra'],cat['dec']))
    valid=np.zeros(len(ra),bool)
    valid[idx]=True
    bits=np.zeros(len(ra),np.uint8)
    bits[idx]=z.radio(ra[idx],dec[idx],cat,tree)
    del tree,cat
    field=np.zeros((len(ra),len(d.MAPS),len(d.RADII)),np.float32)
    tol=np.zeros((len(d.MAPS),len(d.RADII)))
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for k in range(0,len(idx),2048):
            j=idx[k:k+2048]
            v=d.sample(ra[j],dec[j],masks,maps)
            f=v[...,0]-v[...,1]
            field[j]=f
            tol=np.maximum(tol,abs(f-field[j]).max(axis=0))
            if k%(128*2048)==0:
                print('rotations',k+len(j),'/',len(idx),flush=True)
    return dict(valid=valid.reshape(-1,SLOTS),bits=bits.reshape(-1,SLOTS),
            field=field.reshape(len(t),SLOTS,len(d.MAPS),len(d.RADII)),flow=flow,rounding=tol)


def collect(t,read_only=True):
    key=signature(*[Path(m.__file__) for m in [c,z,b,d,p,o,o.geo,o.pc,o.vd,d.im,d.im.x]],
       Path(__file__),o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json',t.anchor.values,
       t[['ra','dec','cra','cdec','r']].values)
    if read_only and not PATH.exists():
        raise ValueError('run radio_rotation_data')
    data=o.pr.cached(PATH,key,lambda:build(t))
    v,f,y=data['valid'],data['bits'],data['field']
    if (v.shape!=(len(t),SLOTS) or f.shape!=v.shape or y.shape!=v.shape+(4,3)
        or v.sum()!=data['flow'][-1] or not np.isfinite(y).all() or f.max()>=64
        or np.any(y[~v]) or np.any(f[~v]) or (np.diff(data['flow'])>0).any()):
        raise ValueError('rotation data')
    return data


def run():
    q,s=d.selected()
    t=anchors(q,s)
    u=collect(t,False)
    rows=[]
    for name,i in samples(t).items():
        n=u['valid'][i].sum(axis=1)
        rows.extend(dict(sample=name,anchors=i.sum(),centers=t.center[i].nunique(),
                     count=k,number=(n==k).sum()) for k in range(SLOTS+1))
        print(name,i.sum(),(n>=8).sum(),(n==SLOTS).sum(),flush=True)
    print('shape',len(t),'flow',u['flow'],'bytes',PATH.stat().st_size,flush=True)
    write('coverage',rows)
    write('precision',[dict(map=name,radius=r,max_error=u['rounding'][i,j])
                 for i,name in enumerate(d.MAPS) for j,r in enumerate(d.RADII)])


if __name__=='__main__':
    run()
