"""X. Filter independent PR4 data at each eligible optical center and register ACT overlap."""
from time import monotonic
import numpy as np
import pandas as pd
from .planck_io import FOLDER,OUT,buffer,mask,galactic,coefficients,VARIANTS,atomic,synth,beam
from .lensing import taper,destination,mask_values
from .matched_maps import load as act,COHORTS
from .conditional_data import targets
from .scale_fields import bands
from .bridge_measure import pairs
from .matched_analysis import frame,basic

RADII=[5,15,30,60]
ACT=['baseline_long_beam','polonly_long_beam','tonly_long_beam','curl_long_beam',
     'diff_f150_f090_long_beam','cib4_core','y4_core','tsznull_core']
FIELDS=['long','low','middle','to400','below100']


def eligibility(a):
    k=(a.z>.4)&(a.z<=.7)
    v={'main':(a.spec==0)&(a.z>.7)&(a.z<=1.1),
       'early_photo':k&(a.spec==0)&(a.mass<1.),'early_spec':k&(a.spec==1),
       'late_photo':(a.spec==0)&(a.z>1.1)&(a.z<=1.35)}
    sel=sum(np.int64(u.values) for u in v.values())
    assert sel.max()==1
    q=a[sel==1].copy()
    for key,x in v.items():
        q.loc[x,'cohort']=key
    test=pairs('photo')
    assert not q.id.isin(np.r_[test.ida.values,test.idb.values]).any()
    assert basic(q).all() and q.id.is_unique
    return q.reset_index(drop=True)


def join_act(a):
    part=[]
    for name in COHORTS:
        b,g=act(name)
        h=frame(b,g)[ACT].rename(columns=lambda k:'act_'+k)
        h['id']=b.id
        part.append(h[basic(b)])
        assert b.id[basic(b)].isin(a.id[a.cohort==name]).all()
    h=pd.concat(part,ignore_index=True)
    a=a.merge(h,how='left',validate='one_to_one')
    a['joint']=a['act_baseline_long_beam'].notna()
    a['act_mask']=mask_values('baseline',a.ra.values,a.dec.values)[0]
    a['guard']=buffer(a.ra.values,a.dec.values)
    assert (a.act_mask[a.joint]>.99).all() and not ((a.act_mask>0.)&(a.guard>0.)).any()
    return a


def neighborhoods(h):
    """Sample the PR4 mask on geodesic circles in the Galactic frame."""
    b=90.-np.rad2deg(h[:,0])
    l=np.rad2deg(h[:,1])
    y={}
    clear=np.ones(len(h),bool)
    for r in RADII:
        hits=np.zeros(len(b))
        for phi in np.arange(16)*np.pi/8.:
            lon,lat=destination(l,b,r,phi)
            u=np.deg2rad(np.column_stack([90.-lat,lon]))
            hits+=mask(u)
        y['fraction'+str(r)]=hits/16.
        clear&=hits==16
        y['inside'+str(r)]=clear.copy()
    return y


def filters():
    ell=np.arange(601)
    low,middle=bands()[:2,:601]
    smooth=beam(ell)
    edge=.5*(1.-np.cos(np.pi*np.clip((400.-ell)/50.,0.,1.)))
    top=.5*(1.-np.cos(np.pi*np.clip((100.-ell)/30.,0.,1.)))
    return {k:f*smooth for k,f in [('long',taper('long')),('low',low),('middle',middle),
                                    ('to400',taper('long')*edge),('below100',low*top)]}


def measure(where,keys=VARIANTS):
    flt=filters()
    out={}
    for k in keys:
        ell,x=coefficients(k)
        for name,f in flt.items():
            maximum=np.flatnonzero(f>0.)[-1]+1
            use=ell<=maximum
            out[k+'_'+name]=synth(x[use]*f[ell[use]],where,maximum)
        np.testing.assert_allclose(out[k+'_long'],out[k+'_low']+out[k+'_middle'],atol=4.e-8)
        _,m=coefficients(k,source='mf')
        out[k+'_mf']=synth(m*flt['long'][ell],where,600)
    return out


def load():
    a=pd.read_csv(FOLDER/'sample.csv',float_precision='round_trip')
    with np.load(FOLDER/'values.npz') as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        out=pd.DataFrame({k:z[k] for k in z if k!='ids'})
    return a,out


def run():
    start=monotonic()
    a=join_act(eligibility(targets()))
    where=galactic(a.ra.values,a.dec.values)
    good=mask(where)
    a['valid']=good
    a['distant']=a.guard>1.
    group=a.groupby(['cohort','joint','distant','valid']).agg(
        n=('id','size'),mean_z=('z','mean'),mean_mass=('mass','mean'))
    group.to_csv(OUT/'pr4_coverage.csv',float_format='%.12g')
    print('mask',len(a),good.sum(),round(monotonic()-start,1),flush=True)
    a=a[good].reset_index(drop=True)
    h=where[good]
    for k,v in neighborhoods(h).items():
        a[k]=v
    a['latitude']=90.-np.rad2deg(h[:,0])
    print('mask circles',round(monotonic()-start,1),flush=True)
    a.to_csv(FOLDER/'sample.csv',index=False)
    data=measure(h)
    atomic(FOLDER/'values.npz',ids=a.id.values,**data)
    print('completed',round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    run()
