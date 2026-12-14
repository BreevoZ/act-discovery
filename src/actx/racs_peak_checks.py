"""Z112. Spatial holdouts, second-epoch controls and alternate microwave surveys."""
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
from . import racs_peak_forecast as z

a,d=z.a,z.d
TRIO=['total','color','peak']
PAIRS=[('color','total'),('peak','total'),('color','peak')]
SPEC=['external','contiguous','epochs','width','flex']
RARE=['narrow','clean_mid','regular','high_snr','not_other','match20','match60','displaced']


def feature_pair(v,case):
    """Add exactly the same covariates to the two nested models."""
    x,y,peak,*_=a.designs(v)
    if case in ['external','contiguous']:
        return [x,y,peak]
    if case not in ['epochs','width','flex']:
        return [x,y]
    f,c=x[:,1],x[:,2]
    if case=='flex':
        add=[f**3,c**3,f*f*c,c*c*f]
        for k in [-.7,-.4,-.1,.4,.7,1.,1.3]:
            h=np.maximum(c-k,0.)
            add.extend([h,f*h])
        for k in [-.5,.2,.9,1.6]:
            h=np.maximum(f-k,0.)
            add.extend([h,c*h])
    else:
        u=np.clip(v.D.values,-np.log(1.5),np.log(1.5))/.1
        add=[u,abs(u),u*c,abs(u)*c,u*f,abs(u)*f]
        if case=='width':
            m=np.clip(v.metric.values/.05,-3.,3.)
            code=v.code.values
            add.extend([m,m*m,m*c,m*m*c,m*f,m*x[:,6],code,code*c,
               np.log(v.noise/.25),np.log(v.p_noise/.25),v.sep/2.,v.p_radius/2.,v.radius/2.,
               (v.p_beam1-13.)/3.,(v.p_beam2-12.)/3.])
    w=np.column_stack(add)
    return [np.c_[x,w],np.c_[y,w]]


def changed_radii(w):
    scene=d.s.scene(*d.u.a.collect())
    idx=scene['idx'][w['index'].values]
    if (idx<0).any():
        raise ValueError('ACT input geometry')
    out={}
    for case in ['main','match20','match60']:
        ok,l=d.s.labels(scene,idx,case)
        np.testing.assert_array_equal(ok,w.south|w.north)
        if case!='main':
            np.testing.assert_allclose(w['act_'+case],l['site'])
            out[case]=l['site_on']
        else:
            np.testing.assert_array_equal(w.act_site_on,l['site_on'])
            np.testing.assert_array_equal(w.act_site_off,l['site_off'])
    return w.assign(**out)


def run_one(w,area,case):
    v,y=a.sky(w,area)
    if case not in SPEC+RARE:
        raise ValueError('case')
    if case in RARE:
        if area not in ['north','south']:
            raise ValueError('ACT controls')
        g={'narrow':v.wide<1.07,'clean_mid':(v.mid_sep<=3.)&(v.mid_flag==0)&(v.mid_code=='S'),
           'regular':abs(v.K)<=.15,'high_snr':v.snr1>=80.,
           'not_other':~(v.at20|(v.spt&(v.spt_sync_on==1.)))}.get(case)
        if g is not None:
            y=y[g.values]
            v=v[g].reset_index(drop=True)
        elif case=='displaced':
            y=(v.act_site_off.values>0.).astype(float)
        elif case in ['match20','match60']:
            y=v[case].values
    mats=feature_pair(v,case)
    return z.estimate(v,y,area,case,mats,TRIO[:len(mats)],PAIRS if len(mats)==3 else PAIRS[:1],
                      case=='contiguous')


def overlap(w):
    rows=[]
    for area in a.AREAS:
        v,y=a.sky(w,area)
        act=((v.south|v.north)&(v.act_site_on>0.)).values
        spt=(v.spt&(v.spt_sync_on>0.)).values
        at20=v.at20.values
        for band,g in zip(z.BANDS,z.bands(v),strict=True):
            h=g&(y>0.)
            rows.append(dict(area=area,band=band,n=g.sum(),events=h.sum(),
                  act=(h&act).sum(),spt=(h&spt).sum(),at20=(h&at20).sum(),
                  triple=(h&act&spt&at20).sum(),any_off=(v.act_site_off[g&(v.north|v.south)]>0.).sum(),
                  original_sky=((v.south|v.north)&g).sum()))
    return rows


def batch(w,tasks,prefix):
    def analyze(pair):
        return run_one(w,*pair)
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs=list(pool.map(analyze,tasks))
    z.save(runs,prefix)


def run():
    w=a.collect(True)
    a.write('overlap',overlap(w))
    tasks=[('spt','external'),('at20','external')]
    tasks.extend((area,case) for case in SPEC[1:] for area in ['north','south'])
    batch(w,tasks,'checks_')


if __name__=='__main__':
    run()
