"""Alternative radio association calculation from FITS WCS and raw catalog columns."""
import gzip
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord,search_around_sky
from astropy import units as u
from . import radio_stats as s,registration_audit as audit

rp=s.rp


def source_coordinates(tag):
    """Fixed column numbers from HEASARC. Independent of the named-field parser."""
    arrays=[]
    with gzip.open(rp.files.path(tag),'rb') as g:
        for line in g:
            if line.strip()==b'<DATA>':
                break
        for chunk in pd.read_csv(g,header=None,sep='|',usecols=[0,1,2],chunksize=120000,
                                 engine='c',float_precision='round_trip'):
            ok=chunk[0]!='<END>'
            if not chunk.loc[ok,0].str.startswith(tag.upper()+' ').all():
                raise ValueError('catalog identity')
            arrays.append(chunk.loc[ok,[1,2]].to_numpy(float))
    table=np.concatenate(arrays)
    if not np.isfinite(table).all() or len(table)!={'nvss':1773484,'sumss':211050}[tag]:
        raise ArithmeticError('independent count')
    return SkyCoord(table[:,0],table[:,1],unit='deg')


def exact(t,source):
    wcs=audit.official()
    center=wcs.pixel_to_world(t.x.values+.5,t.y.values+.5).icrs
    geometry=SkyCoord(*s.r.locations(t,'both'),unit='deg')
    err=center.separation(geometry).arcsec.max()
    if err>1.e-7:
        raise ArithmeticError('WCS')
    ctl=center[:,None].directional_offset_by((np.arange(8)*45.-90.)*u.deg,10.*u.arcmin)
    pos=SkyCoord(np.column_stack([center.ra.deg,ctl.ra.deg]).ravel(),
             np.column_stack([center.dec.deg,ctl.dec.deg]).ravel(),unit='deg')
    i,j,theta,_=search_around_sky(pos,source,40.*u.arcsec)
    pairs=np.column_stack([i//9,i%9,j])
    return pairs,theta.arcsec,err


def compare(t,z,tag):
    pairs,d,err=exact(t,source_coordinates(tag))
    q=s.project(t,z)
    rad=np.hypot(q['west'],q['north'])
    k=rad<=40.
    earlier=np.column_stack([q['center'],q['slot'],q['source']])[k]
    by=lambda v:np.lexsort(v[:,::-1].T)
    np.testing.assert_array_equal(pairs[by(pairs)],earlier[by(earlier)])
    dif=np.max(abs(d[by(pairs)]-rad[k][by(earlier)]))
    if dif>1.e-7:
        raise ArithmeticError('separation')
    hits=np.zeros((len(t),9),int)
    np.add.at(hits,(pairs[:,0],pairs[:,1]),1)
    mark=hits[:,0]-hits[:,1:].mean(axis=1)
    use=(t['mask']=='S')&(t.group=='single')
    # Recover eligible single centers in the direct two-chart image check.
    raw=pd.read_csv(rp.p.OUT/'lattice_boxes.csv')
    raw=raw[raw['mask']=='S']
    code=raw.y*43200+raw.x
    if code.duplicated().any() or not (t.y[use]*43200+t.x[use]).isin(code).all():
        raise ArithmeticError('missing raw box')
    y=mark[use]
    d=t[use]
    group=((d.x.values%3==1)|(d.y.values%3==1)).astype(int)
    block=s.st.sky_blocks(d.ra.values,d.dec.values)
    freq=pd.Series(group).groupby(block).transform('mean').values
    design=group-freq
    avb=design@y/(design@design)
    # Difference per phase opportunity, independent of within-region regression.
    ratio=lambda x:x[group==0].sum()/4.-x[group==1].sum()/5.
    periodic=ratio(y)/ratio(np.ones(len(y)))
    values=pd.read_csv(rp.p.OUT/'radio_test.csv')
    goal=values[values.tag==tag].set_index('test').value
    np.testing.assert_allclose([avb,periodic],[goal.AvB,goal.periodic],atol=1.e-11,rtol=0.)
    return dict(tag=tag,fields=len(t),single=len(d),pairs=len(pairs),
              max_position_arcsec=err,max_separation_arcsec=dif,on=hits[use,0].sum(),
              chance=hits[use,1:].sum()/8.,paired=avb,periodic=periodic)


def run():
    out=[]
    for tag in rp.TAGS:
        t=rp.targets(tag)
        out.append(compare(t,rp.data(t,tag),tag))
        print(out[-1],flush=True)
    rp.write('audit',out)


if __name__=='__main__':
    run()
