"""Z65. ACT apertures at external radio positions and their displaced controls."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import radio_uniform_geometry as h,radio_cluster as cl
from .compact import write_csv,signature

p,b,d,o=h.p,h.b,h.d,h.o
rs=b.rs
BASE=b.BASE.parent/'direct'
SLOTS=['center','west','north','east','south']
BANDS=[0.,5.,10.,20.,50.,100.,200.,500.,1000.,np.inf]
RANGES=[3.7,6.,10.]


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_direct_'+key+'.csv'),pd.DataFrame(rows))


def positions(ra,dec):
    axis=np.arange(4)*np.pi/2.
    u,v=o.geo.destination(ra[:,None],dec[:,None],12.,axis)
    return np.column_stack([ra,u]),np.column_stack([dec,v])


def geographic(area,ra,dec):
    low,high=b.BOUNDS[b.AREAS.index(area)]
    ok=(dec>=low)&(dec<high)
    j=np.flatnonzero(ok)
    for start in range(0,len(j),200000):
        i=j[start:start+200000]
        lat=o.SkyCoord(ra[i],dec[i],unit='deg').galactic.b.deg
        ok[i]=abs(lat)>20.
    return ok


def clearance(area,ra,dec):
    """Flags by position, with exact F, S and I masks at three clearances."""
    ra,dec=ra.ravel(),dec.ravel()
    sky=geographic(area,ra,dec)
    j=np.flatnonzero(sky)
    j=j[np.argsort(dec[j],kind='stable')]
    hdr,prefix=o.vd.grid('mask4')
    j=j[o.pc.caps(prefix,hdr,ra[j],dec[j],16.)]
    del prefix
    code=sky.astype(np.uint8)
    code[j]+=2
    print(area,'footprint',len(j),flush=True)
    for name,offset in [('sources4',2),('inpaint4',5)]:
        i=j
        hdr,prefix=o.vd.grid(name)
        for k,r in enumerate(RANGES):
            i=i[o.pc.caps(prefix,hdr,ra[i],dec[i],r)]
            code[i]+=1<<(offset+k)
            print(area,name,r,len(i),flush=True)
        del prefix
    return code.reshape(-1,len(SLOTS))


def clear(code,j=0):
    required=1+2+(1<<(2+j))+(1<<(5+j))
    return (code&required)==required


def field(area,ra,dec,valid):
    """Round only compensated values. Store zeros at invalid slots."""
    ra,dec=ra.ravel(),dec.ravel()
    take=np.flatnonzero(valid)
    take=take[np.argsort(dec[take],kind='stable')]
    out=np.zeros((len(ra),4,3),np.float32)
    error=np.zeros((4,3))
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for pos in range(0,len(take),2048):
            j=take[pos:pos+2048]
            v=h.sample(ra[j],dec[j],masks,maps)
            y=v[...,0]-v[...,1]
            out[j]=y
            error=np.maximum(error,abs(out[j]-y).max(axis=0))
            if pos%(128*2048)==0:
                print(area,'map',pos+len(j),len(take),flush=True)
    return out.reshape(valid.shape+(4,3)),error


def separations(anchor,cat,tree):
    ra,dec=cat['ra'][anchor],cat['dec'][anchor]
    v=o.rb.xyz(ra,dec)
    m,j=tree.query(v,k=2,workers=3)
    np.testing.assert_allclose(m[:,0],0.,atol=1.e-12)
    nxt=2.*np.arcsin(m[:,1]*.5)/o.geo.ARCMIN
    # An exact coordinate tie simply gives zero isolation.
    z=cl.clusters()[1]
    r,k=cKDTree(o.rb.xyz(z.ra,z.dec)).query(v,workers=3)
    sep=abs(o.geo.vector(ra,dec,z.ra[k],z.dec[k]))
    np.testing.assert_allclose(2.*np.arcsin(r*.5)/o.geo.ARCMIN,sep,atol=1.e-8,rtol=0.)
    return nxt,sep


def build(area):
    o.pr.check_inputs(b.b.LAYERS+d.MAPS)
    tree,cat=h.catalog(area)
    sky=geographic(area,cat['ra'],cat['dec'])
    i=np.flatnonzero(sky)
    u,v=positions(cat['ra'][i],cat['dec'][i])
    flags=clearance(area,u,v)
    center=flags[:,0]
    good=clear(center)
    valid=clear(flags[good])
    y,error=field(area,u[good],v[good],valid)
    anchor=i[good]
    neighbor,cluster=separations(anchor,cat,tree)
    selected={key:cat[key][anchor] for key in ['ra','dec','flux','error','compact']}
    return dict(channel=flags[good],source=anchor.astype(np.int32),**selected,
          neighbor=neighbor,cluster=cluster,field=y,rounding=error,
          original=np.array(len(sky)),before=center,all_flux=cat['flux'][i])

def path(area):
    return BASE/(h.RADIO[area]+'.npz')


def collect(area,read_only=True):
    tag=h.RADIO[area]
    key=signature(Path(__file__),*[Path(x.__file__) for x in (b,h,d,p,p.rp,d.im,d.im.x,
          cl,cl.catalog,o,o.geo,o.pc,o.vd,o.cap_mask)],area,p.rp.files.FILES[tag],
          o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json')
    if read_only and not path(area).exists():
        raise ValueError('run radio_direct_data')
    data=o.pr.cached(path(area),key,lambda:build(area))
    f=data['channel']
    n=len(f)
    valid=clear(f)
    if (f.shape!=(n,5) or data['field'].shape!=(n,5,4,3) or not valid[:,0].all()
       or np.any(data['field'][~valid]) or (np.diff(data['source'])<=0).any()
       or not np.isfinite(data['field']).all() or not np.isfinite(data['all_flux']).all()
       or np.any(data['all_flux']<=0.)):
        raise ArithmeticError('radio inputs')
    np.testing.assert_equal(data['all_flux'][clear(data['before'])],data['flux'])
    np.testing.assert_equal(f[:,0],data['before'][clear(data['before'])])
    for j in range(2):
        if np.any(clear(f,j+1)&~clear(f,j)):
            raise ArithmeticError('nested coverage')
    return data


def flow(area,data):
    z=data['before']
    flags=data['channel']
    n=clear(flags)[:,1:].sum(axis=1)
    rows=[]
    for low,high in zip(BANDS[:-1],BANDS[1:],strict=True):
        h=(data['all_flux']>=low)&(data['all_flux']<high)
        i=h[clear(z)]
        rows.append(dict(area=area,low=low,high=high if np.isfinite(high) else -1,
            sky=h.sum(),F=(h&(z&2!=0)).sum(),S=(h&(z&4!=0)).sum(),I=(h&(z&32!=0)).sum(),
            clear=i.sum(),main=(i&(n>=2)).sum(),all_offsets=(i&(n==4)).sum(),
            six=(i&clear(flags[:,0],1)).sum(),ten=(i&clear(flags[:,0],2)).sum()))
    return rows


def run():
    rows=[]
    check=[]
    for name in b.AREAS:
        a=collect(name,False)
        rows.extend(flow(name,a))
        for i,key in enumerate(d.MAPS):
            for j,r in enumerate(d.RADII):
                check.append(dict(area=name,map=key,radius=r,max_error=a['rounding'][i,j],
                       original=a['original'].item(),clear=len(a['source']),slots=clear(a['channel']).sum()))
        print(name,path(name).stat().st_size,len(a['source']),flush=True)
    write('flow',rows)
    write('precision',check)


if __name__=='__main__':
    run()
