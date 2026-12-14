"""Z110. Alternative binning, match radii, displaced centers and common detections."""
import numpy as np
import pandas as pd
from . import racs_repeat_act as b

a,c=b.a,b.c
CASES=['main','fine','coarse','shift','location','shape','change','low2','mid','axis1','axis2',
       'psf','noise','first','second','M','S','no_at20','strict','close','no_mid_size']


def displaced(cell,on,off,x):
    """Evaluate the centered associations with a common on-target denominator."""
    if not np.isin(on,[0.,1.]).all() or np.any((off<0.)|(off>1.)):
        raise ValueError('labels')
    _,code=np.unique(cell,return_inverse=True)
    n=np.bincount(code)
    def center(y):
        return y-(np.bincount(code,weights=y)/n)[code]
    z=center(on)
    w=center(off)
    scale=z@z
    if scale<=0.:
        raise ArithmeticError('no common support')
    base=(z@x)/scale
    ctrl=(w@x)/scale
    alt=((z-w)@x)/scale
    np.testing.assert_allclose(base-ctrl,alt,atol=1.e-12)
    return base,ctrl,alt


def overlap(w):
    out=[]
    for label,sky in [('all',(w.north|w.south)),('north',w.north),('south',w.south),
                      ('shared',(w.north|w.south)&w.spt)]:
        for meta,g in a.strata(w):
            if meta['structure']!='both':
                continue
            k=g&sky.values
            x=w.act_site_on.values[k].astype(bool)
            y=(w.spt.values&w.spt_sync_on.values.astype(bool))[k]
            z=w.at20.values[k]
            out.append(dict(**meta,area=label,n=k.sum(),act=x.sum(),spt=y.sum(),at20=z.sum(),
                 act_spt=(x&y).sum(),act_at20=(x&z).sum(),spt_at20=(y&z).sum(),all_three=(x&y&z).sum(),
                 act_off=w.act_site_off.values[k].sum(),spt_off=w.spt_sync_off.values[k&w.spt.values].sum()))
    return out


def interventions(w,cases=CASES):
    extra={'M':w.code==1,'S':w.code==0,'no_at20':~w.at20,
            'strict':(w.p_axis>0.)&(abs(w.p_axis-w.major_calc)<.1),
            'close':w.sep<=2.,'no_mid_size':w.mid_flag==0}
    designs=[]
    for case in cases:
        v=extra.get(case)
        design=b.sample(w,'act','flat',1,b.cells(w,case),case,None if v is None else v.values)
        designs.append(design)
    # Get central indicators separately at each radius. The signed catalog variables
    # already contain the subtraction and cannot be interpreted as binary hits.
    d=a.d.d
    sky=d.s.scene(*d.u.a.collect())
    idx=sky['idx'][w['index'].values]
    if (idx<0).any():
        raise ValueError('ACT geometry')
    for case in ['main','match20','match60','raw_center','coord2']:
        ok,y=d.s.labels(sky,idx,case)
        np.testing.assert_array_equal(ok,w.north|w.south)
        if case=='main':
            np.testing.assert_array_equal(y['site_on'],w.act_site_on)
            np.testing.assert_array_equal(y['site_off'],w.act_site_off)
        else:
            if case in ['match20','match60']:
                np.testing.assert_allclose(y['site'],w['act_'+case])
            primary=designs[0]
            designs.append(b.Sample(primary.index,y['site_on'][primary.index],primary.cell,
                                    dict(primary.meta,case=case)))
    return designs


def control(w,fit,arr):
    out=[]
    code=b.cells(w)
    for area in ['act','spt']:
        col='act_site_off' if area=='act' else 'spt_sync_off'
        for band in b.BANDS:
            for flag in [1,0]:
                d=b.sample(w,area,band,flag,code)
                j=fit[0][d.index]
                i=d.index[j]
                z=d.label[j]
                on=d.fit(fit[0],arr)
                off=w[col].values[i]
                base,ctrl,sub=displaced(code[i],z,off,arr[i])
                np.testing.assert_allclose(on,base,atol=1.e-10)
                for k,key in enumerate(c.NAMES):
                    out.append(dict(**d.meta,term=key,n=len(i),events=z.sum(),effective_off=off.sum(),
                                  contributors=(off>0.).sum(),base=base[k],control=ctrl[k],net=sub[k]))
    return out


def run():
    w=a.collect()
    splits=interventions(w)
    data=c.prepare(w)
    controls=control(w,*data[2:])
    common=overlap(w)
    out=b.infer(w,splits,*data)
    base=pd.read_csv(c.ROOT/'results/racs_repeat_act_main.csv')
    for key in b.FOCAL:
        ref=base[(base.primary==1)&(base.term==key)].iloc[0]
        row=next(q for q in out['main'] if q['term']==key and q['case']=='main')
        for name in ['value','low','high']:
            np.testing.assert_allclose(row[name],ref[name],atol=1.e-10)
    m=pd.DataFrame(out['main'])
    c.write('variants',m[m.term.isin([*b.FOCAL,'turn_local','amp1','amp2','width1','width2',
                            'width_mid','weighted','abs_change','log_flux','spectral'])])
    c.write('balance',out['support'])
    c.write('displaced',controls)
    c.write('overlap',common)
    print(m[m.term=='local'][['case','value','low','high']].round(4).to_string(index=False))


if __name__=='__main__':
    run()
