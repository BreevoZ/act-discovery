"""Z44. Native ACT source and inpainting geometry without science-map resampling."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.io import fits
from . import exclusion_grid as g, pair_reference as pr
from .fetch import raw,DERIVED
from .compact import signature

BASE=DERIVED/'velocity'/'compact'/'exclusion'
KEYS=['sources4','inpaint4']
NAMES=['S','I']
RADII=[[6],[12,20]]
SCALE=.99
FILES=['mask4']+KEYS


def grid(h):
    if not (h['CTYPE1']=='RA---CAR' and h['CTYPE2']=='DEC--CAR' and
        h['CRVAL1']==h['CRVAL2']==0. and h['NAXIS1']==43200 and h['NAXIS2']==10320 and
        abs(120*h['CDELT2']-1.)<1.e-12 and abs(120*h['CDELT1']+1.)<1.e-12 and
        h['CRPIX2']==7561. and h['CRPIX1']==21601.):
        raise ValueError('native geometry')
    return g.Grid(h['NAXIS2'],h['NAXIS1'],int(h['CRPIX2']-1))


def coordinates(y,x):
    return ((21600.-x)/120.)%360.,(y-7560.)/120.


def load(stack):
    images=[]
    for key in FILES:
        h=stack.enter_context(fits.open(raw(key),do_not_scale_image_data=True,memmap=True))[0]
        geom=grid(h.header)
        if key!='mask4' and (h.header['BZERO']!=-128 or h.header['BSCALE']!=1 or
             h.data.min()!=128 or h.data.max()!=129):
            raise ValueError('unrecognized source mask')
        images.append(h.data)
    return geom,images


def summary(j):
    with ExitStack() as stack:
        geom,images=load(stack)
        f=images[0]
        mask=images[1+j]==129
        other=images[2-j]
        radii=np.array(RADII[j],float)
        result,(ids,code,ip,pix)=g.invert(mask,geom,radii*SCALE)
        print(NAMES[j],'disk incidence',len(pix),'components',len(result['count']),flush=True)
        fit=[]
        for r in radii:
            k,lo,hi=g.intervals(geom,mask,result['bounds'],ids,code,r)
            fit.append(np.column_stack([k,np.full(len(k),r),lo,hi]))
        result['fit']=np.concatenate(fit)
        inside=f.ravel()[ids]>.99
        second=other.ravel()[ids]==129
        n=len(result['count'])
        for name,test in [('inside',inside),('second',second),('shared',inside&second)]:
            result[name]=np.bincount(code[test],minlength=n)
            result['disk_'+name]=np.add.reduceat(test[pix].astype(int),ip[:-1])
        y,x=result['y'],result['x']
        result.update(placed=f[y,x]>.99,overlap=other[y,x]==129)
        return result


def validate(z):
    n=len(z['count'])
    assert (z['count']>0).all() and z['count'].sum()==z['depth'].sum()
    assert z['missing'].sum()==len(z['uncovered'])==z['depth'][0]
    assert z['private'].sum()==z['depth'][1]
    assert z['pixels'].sum()==np.arange(len(z['depth']))@z['depth']
    for test in ['inside','second','shared']:
        assert (z[test]<=z['count']).all()
        assert (z['disk_'+test]<=z['pixels']).all()
    assert np.all(z['forced']<=z['degree']) and (z['needed']>=z['missing']).all()
    assert np.array_equal(z['kind']==2,z['missing']>0)
    assert np.array_equal(z['kind']==0,z['needed']==0)
    assert z['forced'].sum()==np.count_nonzero(z['private'])
    assert np.all((z['component']>=0)&(z['component']<n))
    if not all(np.isfinite(v).all() for v in z.values()):
        raise ArithmeticError('nonfinite geometry')


def collect(read_only=False):
    stamp=signature(Path(__file__),Path(g.__file__),pr.DATA/'checksums.json',
                    pr.DATA/'sources.json',FILES,RADII,SCALE)
    paths=[BASE/(name+'.npz') for name in NAMES]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('run exclusion_extract first')
        pr.check_inputs(FILES)
    result=[]
    for j,path in enumerate(paths):
        def build():
            part=summary(j)
            validate(part)
            return part
        z=pr.cached(path,signature(stamp,j),build)
        validate(z)
        result.append(z)
    assert result[0]['second'].sum()==result[1]['second'].sum()
    return result


if __name__=='__main__':
    for name,v in zip(NAMES,collect()):
        print(name,'components',len(v['count']),'classes',np.bincount(v['kind']),
            'area',v['count'].sum(),'missing',v['missing'].sum(),'sites',v['degree'].sum(),
            'forced',v['forced'].sum(),'both',v['second'].sum(),flush=True)
