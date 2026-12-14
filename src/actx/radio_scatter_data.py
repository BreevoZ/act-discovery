"""Z72. Local aperture moments away from radio components and pre-mask counts."""
from contextlib import ExitStack
from pathlib import Path
import numpy as np
import pandas as pd
from . import radio_direct as a,radio_uniform_audit as audit
from .compact import signature,write_csv

b,d,rs=a.b,a.d,a.rs
u,h,o,pr=b.b,b.h,b.o,b.o.pr
POWER=19
RADIUS=6.
BASE=b.BASE.parent/'scatter'
GRIDS=[(6,0),(6,3)]
FLUX=np.array([0.,5.,10.,15.,20.,30.,40.,50.,60.,70.,80.,90.,100.,125.,150.,175.,
               200.,300.,500.,1000.,np.inf])
# For each pre-mask set the first columns are additive number, flux and compact label.
COUNT=['n','flux','compact','log_flux']+[f'{k}{j}' for j in range(3) for k in ['S','I','both']]
SCATTER=['n']+[f'{k}_{m}_{j}' for k in ['sq','abs','sum'] for m in d.MAPS for j in range(3)]


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_scatter_'+key+'.csv'),pd.DataFrame(rows))


def path(area):
    return BASE/(h.RADIO[area]+'.npz')


def mask_counts(flags,flux,compact):
    if not ((flags&3)==3).all() or not np.all(flux>0.):
        raise ValueError('footprint')
    y=[np.ones(len(flux)),flux,compact,np.log(flux)]
    for j in range(3):
        y.extend([(flags&(4<<j))>0,(flags&(32<<j))>0,b.clear(flags,j)])
    return np.column_stack(y)


def catalogue(area,data,ref):
    tree,cat=ref
    idx=np.flatnonzero(b.geographic(area,cat['ra'],cat['dec']))
    flags=data['before']
    np.testing.assert_array_equal(data['all_flux'],cat['flux'][idx])
    np.testing.assert_array_equal(idx[b.clear(flags)],data['source'])
    keep=(flags&2)>0
    ii=idx[keep]
    raw=flags[keep]
    neighbor,cluster=b.separations(ii,cat,tree)
    stable=(neighbor>3.)&(cluster>10.)
    np.testing.assert_allclose(neighbor[b.clear(raw)],data['neighbor'],atol=1.e-8)
    np.testing.assert_allclose(cluster[b.clear(raw)],data['cluster'],atol=1.e-8)
    flux=cat['flux'][ii]
    sub=np.searchsorted(FLUX,flux,side='right')-1
    count=mask_counts(raw,flux,cat['compact'][ii])
    out={}
    for j,scale in enumerate(GRIDS):
        sky=rs.sky_blocks(cat['ra'][ii],cat['dec'][ii],*scale)
        code=sky*100+sub*2+stable
        keys,_,sums=rs.counts(code,count)
        out['group'+str(j)]=keys
        out['exposure'+str(j)]=sums
        np.testing.assert_allclose(sums.sum(axis=0),count.sum(axis=0),rtol=1.e-9)
    return out


def points(area,half):
    """Use a complete initial Sobol net, subsampling before any masks."""
    rec=u.collect(area,half)
    ra,dec=u.points(area,half)
    if signature(ra,dec)!=rec['coordinates'].item():
        raise ValueError('Z63 coordinates')
    n=2**POWER
    small=u.points(area,half,POWER)
    np.testing.assert_array_equal(small[0],ra[:n])
    np.testing.assert_array_equal(small[1],dec[:n])
    idx=np.flatnonzero(np.unpackbits(rec['bits'])[:n])
    j=idx[np.argsort(dec[idx],kind='stable')]
    return ra[j],dec[j]


def features(field):
    z=field.reshape(len(field),-1)
    return np.column_stack([np.ones(len(field)),z*z,abs(z),z])


def moments(cell,clear,field):
    """Only group sums. Position and map samples are transient."""
    if np.any(~np.isfinite(field)) or clear.dtype!=bool:
        raise ValueError('apertures')
    v=features(field)
    keys,_,tot=rs.counts(cell,np.stack([v,v*clear[:,None]],axis=1))
    np.testing.assert_allclose(tot[:,0,0].sum(),len(cell))
    np.testing.assert_allclose(tot[:,1,0].sum(),clear.sum())
    np.testing.assert_allclose(tot.sum(axis=0)[1],v[clear].sum(axis=0),atol=1.e-7,rtol=1.e-9)
    return keys,tot


def sites(area,half,ref,masks,maps):
    ra,dec=points(area,half)
    tree,cat=ref
    dist=tree.query(o.rb.xyz(ra,dec),workers=3)[0]
    clear=dist>2*np.sin(.5*RADIUS*o.geo.ARCMIN)
    if RADIUS<=2*np.sqrt(2.)*d.RADII[d.MAIN]:
        raise ArithmeticError('overlap at the primary radius')
    values=np.empty((len(ra),len(d.MAPS),3))
    for i in range(0,len(ra),2048):
        j=slice(i,i+2048)
        field=h.sample(ra[j],dec[j],masks,maps)
        values[j]=field[...,0]-field[...,1]
    rng=np.random.default_rng(88759+half+2*u.AREAS.index(area))
    test=np.unique(np.r_[rng.choice(len(ra),160,replace=False),np.arange(16),len(ra)-1-np.arange(16),
                     np.argsort(abs(ra-180.))[:16],np.argsort(abs(dist-RADIUS*o.geo.ARCMIN))[:16]])
    hits=audit.p.scan(ra[test],dec[test],cat['ra'],cat['dec'],RADIUS)
    np.testing.assert_equal(clear[test],[len(j)==0 for j,r in hits])
    native=audit.pixels(ra[test],dec[test],masks,maps)
    err=np.max(abs(native[...,0]-native[...,1]-values[test]),axis=(0,2))
    if err.max()>1.e-8:
        raise ArithmeticError('WCS scatter')
    out={}
    for j,scale in enumerate(GRIDS):
        cell=rs.sky_blocks(ra,dec,*scale)
        k,tot=moments(cell,clear,values)
        key=f'{j}_{half}'
        out['cell'+key]=k
        out['sites'+key]=tot
    out['audit'+str(half)]=np.r_[len(test),clear[test].sum(),err]
    print(area,half,len(ra),clear.sum(),out['audit'+str(half)],flush=True)
    return out


def build(area,data):
    ref=h.catalog(area)
    out=catalogue(area,data,ref)
    print(area,'footprint complete',flush=True)
    with ExitStack() as stack:
        masks,maps=d.im.images(stack)
        for half in range(2):
            out.update(sites(area,half,ref,masks,maps))
    return out


def collect(area,read_only=True):
    if read_only and not path(area).exists():
        raise ValueError('run radio_scatter_data')
    modules=(b,a,h,u,d,d.im,d.im.x,b.p.rp,b.p.rp.files,rs,audit,audit.p)
    key=signature(Path(__file__),*[Path(z.__file__) for z in modules],
            b.path(area),*[u.path(area,half) for half in range(2)],
            b.p.rp.files.FILES[h.RADIO[area]],pr.DATA/'checksums.json',pr.DATA/'sources.json')
    result=pr.cached(path(area),key,lambda:build(area,b.collect(area)))
    for j in range(len(GRIDS)):
        n=result['exposure'+str(j)]
        if (n.shape[1]!=len(COUNT) or (n[:,0]<=0).any() or (n[:,4:]>n[:,:1]).any()
            or not np.isfinite(n).all()):
            raise ValueError('exposures')
        for half in range(2):
            v=result[f'sites{j}_{half}']
            if (v.shape[1:]!=(2,len(SCATTER)) or not np.isfinite(v).all() or
                 (v[:,0,0]<=0).any() or (v[:,0,0]<v[:,1,0]).any()):
                raise ValueError('moments')
    return result


def run(rebuild=False):
    if rebuild or any(not path(area).exists() for area in u.AREAS):
        pr.check_inputs(u.b.LAYERS+d.MAPS)
    rows=[]
    for area in u.AREAS:
        t=collect(area,rebuild)
        if rebuild:
            audit.equal('scatter',area,t,build(area,b.collect(area)))
        for half in range(2):
            info=t['audit'+str(half)]
            counts=t[f'sites0_{half}'][:,:,0].sum(axis=0)
            rows.append(dict(area=area,half=half,net=2**POWER,accepted=counts[0],far=counts[1],
                         radio_F=t['exposure0'][:,0].sum(),tested=info[0],tested_far=info[1],
                         **dict(zip(d.MAPS,info[2:],strict=True)),bytes=path(area).stat().st_size))
    if not rebuild:
        write('audit',rows)
    print(pd.DataFrame(rows).to_string(index=False),flush=True)


if __name__=='__main__':
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    run(bool(sys.argv[1:]))
