"""Z116. Select low2/mid anchors and measure ACT outcomes before querying low1."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree
from . import racs_mid_sample as d,racs_epochs_data as b
from .compact import ROOT,signature,write_csv

o,r=b.o,b.b.r
AREAS=['north','south']
PATH=r.BASE/'affine_coverage.npz'
SHIFTS=[-2.,-1.,-.5,-.25,.25,.5,1.,2.]


def write(key,table):
    write_csv(ROOT/'results'/('racs_affine_'+key+'.csv'),pd.DataFrame(table))


def mid_catalog():
    tab=d.mid.collect()
    v=dict(id=tab.id.values,ra=tab.ra.values,dec=tab.dec_corr.values,
         peak=tab.peak_flux.values,flux=tab.total_flux.values,
         flag=tab.flag.values,single=tab.s_code.values=='S')
    if np.any(v['peak']<=0.) or not tab.id.is_unique:
        raise ValueError('mid projection')
    return cKDTree(o.rb.xyz(v['ra'],v['dec'])),v


def stages(p):
    return dict(isolated=p['near']>90.,mutual=p['back'],sep=p['sep']<=6.,
                isolated_mid=p['p_near']>90.,mid_S=p['p_single'],mid_zero=p['p_flag']==0)


def initial():
    ref=b.b.second()
    v=ref[1]
    good=(v['flux']>=40.)&(v['flux']<300.)&np.isin(v['flag'],[0,1])
    ii=np.flatnonzero(good)
    lat=SkyCoord(v['ra'][ii],v['dec'][ii],unit='deg').galactic.b.deg
    idx=ii[b.b.domain(v['dec'][ii],lat)]
    mid=mid_catalog()
    p=r.join(idx,ref,mid)
    r.direct(p,v,mid[1])
    flow=[]
    keep=np.ones(len(idx),bool)
    for key,mask in dict(start=keep.copy(),**stages(p)).items():
        keep&=mask
        flow.append(dict(step=key,n=keep.sum(),north=(keep&(v['dec'][idx]>=-40.)).sum(),
                         south=(keep&(v['dec'][idx]< -40.)).sum()))
    checks=[]
    for shift in SHIFTS:
        j,dist,mutual,near=b.b.d.match(idx,ref,mid,shift)
        valid=(p['near']>90.)&mutual&(dist<=6.)&(near>90.)&mid[1]['single'][j]&(mid[1]['flag'][j]==0)
        checks.append(dict(side='mid',shift=shift,tried=len(idx),found=valid.sum()))
    w=pd.DataFrame(dict(index=idx[keep],mid=p['p_id'][keep],mid_sep=p['sep'][keep],
                    mid_peak=p['p_peak'][keep],mid_flux=p['p_flux'][keep]))
    for name in ['id','ra','dec','flux','peak','flag','simple','field','near','radius','noise']:
        w[name]=p['near'][keep] if name=='near' else v[name][idx[keep]]
    if not w.id.is_unique or not w.mid.is_unique:
        raise ValueError('radio duplicates')
    return ref,w,flow,checks


def cap(ra,dec):
    """Footprint test only, including positions with subsequent source rejection."""
    b.pr.check_inputs(['mask4'])
    x,y=ra.ravel(),dec.ravel()
    g=b.b.domain(y,SkyCoord(x,y,unit='deg').galactic.b.deg)
    j=np.flatnonzero(g)
    j=j[np.argsort(y[j],kind='stable')]
    h,grid=o.vd.grid('mask4')
    valid=np.zeros(len(x),bool)
    valid[j]=o.pc.caps(grid,h,x[j],y[j],16.)
    del grid
    i=np.unique(np.r_[np.linspace(0,len(x)-1,123,dtype=int),
            np.argsort(abs(x-180.))[:15],np.flatnonzero(g&~valid)[:25]])
    with fits.open(b.e.raw('mask4'),memmap=True) as f:
        check=[]
        for m in range(0,len(i),18):
            use=i[m:m+18]
            fail=b.audit.direct(x[use],y[use],f[0].data,WCS(f[0].header),16.,cover=True)[1]
            check.extend(g[use]&~fail)
    np.testing.assert_array_equal(valid[i],check)
    return dict(eligible=valid.reshape(ra.shape),checked=len(i))


def labels(w,rebuild=False):
    ra,dec=b.positions(dict(ra=w.ra.values,dec=w.dec.values),np.arange(len(w)))
    ra,dec=ra[:,[0,5,6,7,8]],dec[:,[0,5,6,7,8]]
    key=signature(Path(__file__),Path(b.__file__),Path(o.pc.__file__),Path(o.vd.__file__),
                  b.pr.DATA/'checksums.json',w.id.values,ra,dec)
    rec=b.pr.cached(PATH,key,lambda:cap(ra,dec))
    valid=rec['eligible']
    if rebuild:
        check=cap(ra,dec)
        np.testing.assert_array_equal(valid,check['eligible'])
        print('rechecked native WCS and',valid.size,'caps',flush=True)
    dist=d.s.h.query(d.s.h.centers()['S'],ra,dec,.5,False)['distance']
    use=valid[:,0]&(valid[:,1:].sum(axis=1)>=2)
    n=valid[:,1:].sum(axis=1)
    return w.assign(covered=valid[:,0],controls=n,eligible=use,
        north=use&(w.dec>=-40.),south=use&(w.dec< -40.),act_distance=dist[:,0],
        act=dist[:,0]<=40.,off=((dist[:,1:]<=40.)&valid[:,1:]).sum(axis=1)/np.maximum(n,1))


def attach(ref,w,checks):
    cat=r.reference()
    q=r.join(w['index'].values,ref,cat)
    r.direct(q,ref[1],cat[1])
    np.testing.assert_array_equal(q['ref_id'],w.id)
    good=q['back']&(q['sep']<=10.)&(q['p_n']==1)
    for shift in SHIFTS:
        j,dist,back,near=b.b.d.match(w['index'].values,ref,cat,shift)
        match=back&(dist<=10.)&(cat[1]['n'][j]==1)
        checks.append(dict(side='low1',shift=shift,tried=w.eligible.sum(),found=(w.eligible&match).sum()))
    w=w.assign(found=good,sep=q['sep'],back=q['back'],low_id=q['p_id'],nlow=q['p_n'],
        low_near=q['p_near'],p1=q['p_peak'],t1=q['p_flux'],noise1=q['p_noise'],tile=q['p_tile'])
    if not w.low_id[w.found].is_unique or (w.p1[w.found]<=0.).any() or (w.noise1[w.found]<=0.).any():
        raise ValueError('low1 data')
    return w.assign(R=np.log(w.t1/w.p1),snr=w.p1/w.noise1)


def collect(rebuild=False):
    ref,w,flow,checks=initial()
    v=labels(w,rebuild)
    for key,mask in [('center',v.covered),('ACT',v.eligible)]:
        flow.append(dict(step=key,n=mask.sum(),north=(mask&(v.dec>=-40.)).sum(),
                         south=(mask&(v.dec< -40.)).sum()))
    return attach(ref,v,checks),flow,checks


def coverage(v):
    old,_=d.collect()
    old=old[d.eligible(old)].set_index('r2')
    rows=[]
    for tag in AREAS:
        z=v[v[tag]]
        new=z[z.found]
        common=new[new.id.isin(old.index)]
        prior=old.loc[common.id]
        np.testing.assert_array_equal(common.low_id,prior.r1)
        np.testing.assert_array_equal(common.mid,prior.mid_id)
        np.testing.assert_allclose(common.p1.values,prior.flux.values/prior.wide.values)
        curved=common.act.values!=prior.act_site_on.values
        rows.append(dict(area=tag,n=len(z),hits=int(z.act.sum()),found=len(new),events=int(new.act.sum()),
                 missing=len(z)-len(new),miss_events=int(z.act[~z.found].sum()),
                 near10=(z.sep<=10.).sum(),reciprocal=(z.back&(z.sep<=10.)).sum(),
                 near3=(new.sep<=3.).sum(),low_wide=(new.t1/new.p1>=1.12).sum(),
                 snr=new.snr.median(),effective=1./np.sqrt(np.mean(new.snr.values**(-2))),
                 mean_ratio=new.R.mean(),sd_ratio=new.R.std(),prior=len(prior),
                 prior_sky=prior[tag].sum(),other_outcomes=curved[prior[tag].values].sum(),
                 flag0=(z.flag==0).sum(),code_s=z.simple.sum()))
    return rows


def run():
    import sys
    if sys.argv[1:] not in [[],['--rebuild']]:
        raise SystemExit('optional --rebuild only')
    w,flow,checks=collect(bool(sys.argv[1:]))
    audit=coverage(w)
    for key,t in [('flow',flow),('shifts',checks),('sample',audit)]:
        write(key,t)
        print(pd.DataFrame(t).to_string(index=False))
    print('coverage checkpoint',PATH.stat().st_size,'bytes',flush=True)


if __name__=='__main__':
    run()
