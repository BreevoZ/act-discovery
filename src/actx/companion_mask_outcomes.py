"""Z58. Outcomes at each galaxy and eight 12 arcmin offsets, from local data only."""
from pathlib import Path
import numpy as np
from astropy.io import fits
from scipy.spatial import cKDTree
from . import companion_mask_data as o,radio_pairs as rp,exclusion_extract as x
from .compact import signature

SLOTS=9
SEARCH=60.
MISS=65535
RADIUS=3.7
OFFSET=12.
KEYS=['veto','required','nvss']


def positions(q,j):
    ra,dec=q.ra.values,q.dec.values
    if j==0:
        return ra,dec
    return o.geo.destination(ra,dec,OFFSET,(j-1)*np.pi/4.)


def pixel(im,hdr,ra,dec):
    u,v=o.geo.car_xy(hdr,ra,dec)
    col=np.floor(u+.5).astype(int)%im.shape[1]
    row=np.floor(v+.5).astype(int)
    if row.min()<0 or row.max()>=im.shape[0]:
        raise ValueError('declination')
    return im[row,col]==129


def veto(q,trace=True):
    o.pr.check_inputs(['sources4','inpaint4'])
    flags=np.zeros((len(q),SLOTS),np.uint8)
    for bit,name in enumerate(['sources4','inpaint4']):
        hdr,prefix=o.vd.grid(name)
        with fits.open(o.raw(name),memmap=True,do_not_scale_image_data=True) as hdul:
            im=hdul[0].data
            x.grid(hdr)
            for j in range(SLOTS):
                ra,dec=positions(q,j)
                flag=pixel(im,hdr,ra,dec)
                order=np.argsort(dec,kind='stable')
                loss=np.zeros(len(q),bool)
                loss[order]=~o.pc.caps(prefix,hdr,ra[order],dec[order],RADIUS)
                if np.any(flag&~loss):
                    raise ArithmeticError('non-nested veto')
                flags[:,j]+=(flag.astype(np.uint8)<<bit)+(loss.astype(np.uint8)<<(bit+2))
                if trace and j%4==0:
                    print(name,'position',j,'of 8',flag.sum(),loss.sum(),flush=True)
        del prefix,im
    return dict(mask=flags)


def sites():
    """Associations at required sites including multiple sites of a single component."""
    z=x.collect(read_only=True)[0]
    k=np.flatnonzero(z['private']>0)
    if len(k)!=z['forced'].sum():
        raise ValueError('site count')
    y=z['y'][k].astype(int)
    u=z['x'][k].astype(int)
    ra,dec=x.coordinates(y+.5,u+.5)
    simple=z['degree'][z['component'][k]]==1
    A=(u%3==1)|(y%3==1)
    return ra,dec,k,1+simple.astype(np.int8)+2*A.astype(np.int8)


def points(key):
    if key=='required':
        return sites()
    if key!='nvss':
        raise KeyError(key)
    rp.files.validate(rp.files.path(key),key)
    d=rp.catalog(key)
    return d['ra'],d['dec'],np.arange(len(d['ra'])),None


def nearest(ra,dec,ref,tree):
    distance,index=tree.query(o.rb.xyz(ra,dec),k=1,workers=3,
                distance_upper_bound=2*np.sin(SEARCH*o.geo.ARCMIN/120.)+1.e-12)
    i=np.flatnonzero(np.isfinite(distance))
    j=index[i]
    r=60.*abs(o.geo.vector(ra[i],dec[i],ref[0][j],ref[1][j]))
    np.testing.assert_allclose(r,120.*np.arcsin(.5*distance[i])/o.geo.ARCMIN,rtol=0.,atol=4.e-9)
    # Upward milliarcsecond rounding keeps <= integer arcsec queries exact.
    use=r<=SEARCH
    return i[use],j[use],np.ceil(r[use]*1000.).astype(np.uint16)


def identify(q,key,ref=None,trace=True):
    if ref is None:
        ref=points(key)
    tree=cKDTree(o.rb.xyz(*ref[:2]))
    result=np.full((len(q),SLOTS),MISS,dtype=np.uint16)
    indices=np.full(len(q),-1,dtype=np.int32)
    if key=='required':
        kind=np.zeros((len(q),SLOTS),np.uint8)
    for slot in range(SLOTS):
        ra,dec=positions(q,slot)
        i,j,dist=nearest(ra,dec,ref,tree)
        result[i,slot]=dist
        if key=='required':
            kind[i,slot]=ref[3][j]
        if slot==0:
            indices[i]=ref[2][j]
        if trace and slot%4==0:
            print(key,'position',slot,'of 8',len(i),flush=True)
    out={key:result,key+'_id':indices}
    if key=='required':
        out['kind']=kind
    return out


def stamp(q,key):
    files=[__file__,o.__file__,o.vd.__file__,o.pc.__file__,o.cap_mask.__file__,o.geo.__file__,
           o.rb.__file__,x.__file__,x.g.__file__,rp.__file__]
    return signature(*map(Path,files),o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json',
             rp.files.FILES['nvss'],key,q.id.values,q[['ra','dec']].values)


def collect(q,read_only=True):
    result={}
    for name in KEYS:
        path=o.BASE/(name+'.npz')
        if read_only and not path.exists():
            raise ValueError('run companion_mask_outcomes first')
        d=o.pr.cached(path,stamp(q,name),lambda:veto(q) if name=='veto' else identify(q,name))
        result.update(d)
        if not read_only:
            print('bytes',name,path.stat().st_size,flush=True)
    return result


def check(d):
    s,i,ap,ip=[(d['mask']&k)>0 for k in (1,2,4,8)]
    if np.any(s&~ap) or np.any(i&~ip):
        raise ArithmeticError('bad veto')
    if np.any((d['required']<=60000)&~s):
        raise ArithmeticError('association outside disk')
    np.testing.assert_equal(d['kind']>0,d['required']!=MISS)
    for key in ['nvss','required']:
        np.testing.assert_equal(d[key][:,0]!=MISS,d[key+'_id']>=0)


def run():
    t,data=o.collect()
    q,s=o.selected(t,data)
    del data,t,s
    d=collect(q,False)
    check(d)
    rows=[]
    for j in range(SLOTS):
        mask=d['mask'][:,j]
        rows.append(dict(position=j,anchors=len(q),S=((mask&1)>0).sum(),I=((mask&2)>0).sum(),
             pixel=((mask&3)>0).sum(),S37=((mask&4)>0).sum(),I37=((mask&8)>0).sum(),
             aperture=((mask&12)>0).sum(),required40=(d['required'][:,j]<=40000).sum(),
             nvss20=(d['nvss'][:,j]<=20000).sum()))
    o.write('outcomes',rows)


if __name__=='__main__':
    run()
