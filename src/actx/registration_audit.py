"""Independent FITS WCS and Astropy join. Paired comparisons and position histograms."""
import numpy as np
import pandas as pd
from astropy import units as units
from astropy.io import fits
from astropy.coordinates import SkyCoord,search_around_sky
from astropy.wcs import WCS
from . import registration_stats as s

r=s.r
p=r.p


def official():
    with fits.open(p.c.x.raw('sources4'),do_not_scale_image_data=True,memmap=True) as hdus:
        return WCS(hdus[0].header)


def sky_query(wcs,t,shift,targets):
    """Test source sky coordinates with no coordinate inversion from the estimator."""
    a,d=r.STEPS[shift]
    points=wcs.pixel_to_world(t.x.to_numpy()+a,t.y.to_numpy()+d)
    if points.frame.name!='icrs':
        points=points.icrs
    k=np.arange(len(t))
    native=SkyCoord(*r.locations(t,shift),unit='deg')
    error=points.separation(native).arcsec.max()
    if error>1.e-7:
        raise ArithmeticError('WCS')
    angles=np.arange(8)*45.*units.deg
    ctl=points[:,None].directional_offset_by(angles,10.*units.arcmin)
    pos=SkyCoord(np.column_stack([points.ra.deg,ctl.ra.deg]).ravel(),
                 np.column_stack([points.dec.deg,ctl.dec.deg]).ravel(),unit='deg')
    i,j,theta,_=search_around_sky(pos,targets,60.*units.arcsec,storekdtree='small_search')
    value=np.exp(-.5*(theta.arcsec/14.)**2)
    score=np.bincount(i,weights=value,minlength=9*len(k)).reshape(-1,9)
    return (score[:,0]-score[:,1:].mean(axis=1),float(error),len(i),len(np.unique(j)))


def audit(t,z,use):
    a=r.vd.catalog('lrg')
    targets=SkyCoord(a.ra.values,a.dec.values,unit='deg')
    wcs=official()
    rows=[]
    for shift in ['native','both','north','west']:
        compare,err,joins,sources=sky_query(wcs,t[use],shift,targets)
        calc=r.score(r.project(t,z,shift),len(t))[use,0]
        diff=abs(calc-compare).max()
        if diff>1.e-7:
            raise ArithmeticError('pointing check')
        rows.append(dict(model=shift,centers=len(compare),pairs=joins,distinct=sources,
          max_wcs_arcsec=err,max_score=diff,score=compare.mean()))
    return rows


def differential(t,z,use,tag,out):
    models=r.MODELS
    b=s.sky_blocks(t.ra.values[use],t.dec.values[use])
    a=np.stack([r.score(r.project(t,z,key),len(t))[use] for key in models],axis=1)
    key,m,x=s.counts(b,a)
    native=models.index('native')
    y=x[:,s.BOTH,None,:]-x
    val,se,loo=s.summarize(m,y)
    for k,name in enumerate(models):
        out['paired'].append(dict(sample=tag,reference=name,fields=len(b),regions=len(m),
            score=x[:,k,0].sum()/len(b),gain=val[k,0],se=se[k,0],
            on_change=val[k,1],on_se=se[k,1],control_change=val[k,2],control_se=se[k,2],
            minimum=loo[:,k,0].min(),maximum=loo[:,k,0].max()))
    boot=s.bootstrap(m,x[:,:,0],9999)
    good=boot[:,native]>0
    ratio=boot[good,s.BOTH]/boot[good,native]
    low,high=np.percentile(ratio,[2.5,97.5])
    out['ratio'].append(dict(sample=tag,ratio=x[:,s.BOTH,0].sum()/x[:,native,0].sum(),
          draws=len(boot),positive=good.sum(),low=low,high=high))


def histogram(t,z,use,tag):
    q=r.project(t,z,'native')
    i=q['center']
    ok=use[i]
    # Plot the two native FITS coordinate offsets, expressing RA in coordinate arcsec.
    # Evaluate the exact coordinate differences, including at the seam.
    a,d=p.positions(t.ra.values,t.dec.values)
    k=(i,q['slot'])
    if 'ra' in z:
        u,v=z['ra'],z['dec']
    else:
        vec=z['west']+1j*z['north']
        u,v=p.geo.destination(a[k],d[k],abs(vec)/60.,np.angle(vec))
    west=((a[k]-u+180.)%360.-180.)*3600.
    north=(v-d[k])*3600.
    edges=np.arange(-60.,61.,3.)
    def bins(use):
        return np.histogram2d(north[use],west[use],bins=[edges,edges])[0]
    on=bins(ok&(q['slot']==0))
    ctl=bins(ok&(q['slot']!=0))/p.NCTRL
    mid=(edges[:-1]+edges[1:])*.5
    x,y=np.meshgrid(mid,mid)
    return pd.DataFrame(dict(sample=tag,fields=use.sum(),west=x.ravel(),north=y.ravel(),
           on=on.ravel(),control=ctl.ravel(),excess=(on-ctl).ravel()))


def run():
    out=dict(paired=[],ratio=[])
    density=[]
    t=r.optical_targets()
    z=r.data(t,'lrg')
    main=t.group.isin(r.c.AXES).values
    check=audit(t,z,main&~t.west.values)
    print(pd.DataFrame(check).to_string(index=False),flush=True)
    p.write('audit',pd.DataFrame(check))
    for key,k in [('lrg_east',~t.west.values),('lrg_west',t.west.values)]:
        differential(t,z,main&k,key,out)
        density.append(histogram(t,z,main&k,key))
    t,_=p.sample()
    z=p.data(t)
    main=t.group.isin(r.c.AXES).values
    for key,k in [('xray',(t['mask'].values=='S')),('inpaint',(t['mask'].values=='I')),
                  ('south',(t['mask'].values=='S')&(t.dec.values<-30))]:
        differential(t,z,main&k,key,out)
        density.append(histogram(t,z,main&k,key))
    p.write('density',pd.concat(density,ignore_index=True))
    for name,tbl in out.items():
        p.write(name,pd.DataFrame(tbl))


if __name__=='__main__':
    run()
