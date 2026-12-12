"""V1. Sensitivity to matching, sample composition, source cuts and error cells."""
import numpy as np
import pandas as pd
from .matched_analysis import basic,frame,OUT
from .matched_maps import COHORTS,load
from .matched_rank import Contrast,paired,add
from .matched_literal import MAIN
from .measure import sky_blocks
from .cap_mask import good_caps
from .aperture_pairs import E

CHECK=MAIN+['y4_core','cib2_core','baseline_main_beam','cib4_small_beam','cib4_outer','zW1','S']


def composition(a,g):
    k=basic(a)
    z=a.z.values
    N=a.Ngal.values
    mid=.7 if a.mass.max()<1. else 1.
    ratio=a.r500.values*E(z)**(2./3.)
    yield 'main',k,{}
    for tag,mask in [('all_counts',k|(N>15)),('N6',N==6),('N7',N==7),('N8',N==8),('N9',N==9),
                     ('N6_7',N<=7),('N8_10',(N>=8)&(N<=10)),('N11_15',(N>10)&k),
                     ('N16_25',(N>15)&(N<=25)),('Nge8',(N>=8)&k),('Nge10',(N>=10)&k)]:
        yield tag,mask,{}
    for label,ok in [('i',a.source==1),('no_i',a.source==2),('lower_mass',a.mass<mid),
                     ('higher_mass',a.mass>=mid),('below_070',a.mass<.7),('M070_100',a.mass.between(.70,.99)),
                     ('low_z',z<=np.median(z)),('high_z',z>np.median(z)),('north',a.dec>=0.),('south',a.dec<0.),
                     ('r80',ratio<=.80),('r70',ratio<=.70),('clean17',a.inpaint&a.sources),('inpaint17',a.inpaint),
                     ('strict_k',g['mask_60']>.99),('cib_lensing',g['cibdeproj_mask']>.99),
                     ('bcg_low',a.bcg<11.5),('bcg_high',a.bcg>=11.5)]:
        yield label,k&np.asarray(ok),{}
    for label,options in [('area2',dict(parts=3)),('area1',dict(parts=6)),('area3',dict(parts=2)),
                          ('width12',dict(width=12.)),('width18',dict(width=18.)),('shift',dict(offset=3.)),
                          ('local12',dict(width=12.,parts=2)),('thin_z',dict(dz=.005)),('narrow_z',dict(dz=.01)),
                          ('z_shift',dict(shift=.01)),('coarse_z',dict(dz=.05)),('omit_N',dict(count='none')),
                          ('paired_N',dict(count='pair')),('rank_richness',dict(key='richness'))]:
        yield label,k,options
    for label,value,width in [('BCG20',a.bcg,.2),('BCG10',a.bcg,.1),('BCG05',a.bcg,.05),
                               ('zW1',a.zW1,.2),('r500',a.logR,.05),('central_zmag',a.zmag,.25)]:
        yield label,k,dict(extra=[np.floor(value.values[k]/width+1.e-7).astype(int)])


def assess(name,variant,a,y,**kw):
    if len(a)<100:
        return None
    try:
        q=Contrast(a,**kw)
    except ValueError as err:
        if 'supported cells' in str(err):
            return None
        raise
    if len(q.block)<10 or q.meta['pairs']<100:
        return None
    fit=q.evaluate(y)
    result=dict(cohort=name,variant=variant,**q.meta,**paired(fit))
    for i,key in enumerate(y.columns):
        if key in CHECK[:2]:
            continue
        result.update({key:fit.mean[i],key+'_se':fit.se[i]})
    return result


def broader(a,out,name):
    q=Contrast(a)
    fit=q.evaluate(out)
    # Coarsen whole geographic cells. No splitting pairs across sampling units.
    lat,lon=np.divmod(fit.block,1000)
    dec=(lat+.5)*6.-90.
    count=np.maximum(1,np.rint(np.cos(np.deg2rad(dec))*60.).astype(int))
    ra=(lon+.5)*360./count
    np.testing.assert_equal(sky_blocks(ra,dec),fit.block)
    cov=[]
    for width,offset in [(6.,0.),(9.,0.),(9.,3.),(12.,0.),(12.,5.),(18.,0.),(18.,7.),(24.,0.)]:
        blocks,g=np.unique(sky_blocks(ra,dec,width,offset),return_inverse=True)
        n=len(blocks)
        score=add(g,fit.scores,n)
        se=np.sqrt((score*score).sum(axis=0)*n/(n-1))
        if not cov:
            np.testing.assert_allclose(se,fit.se,atol=1.e-12)
        for key,x,err in zip(out.columns,fit.mean,se):
            cov.append(dict(cohort=name,width=width,offset=offset,blocks=n,field=key,value=x,se=err,t=x/err))
    return cov


def main():
    results=[]
    cells=[]
    mask_coord=[]
    for name in COHORTS:
        a,g=load(name)
        y=frame(a,g)[CHECK]
        active=basic(a)
        for variant,k,kw in composition(a,g):
            z=y.loc[k]
            if variant=='cib_lensing':
                z=z.assign(cibdeproj_long=g['cibdeproj_long_beam'][k],
                           delta_cibdeproj=(g['cibdeproj_long_beam']-g['baseline_long_beam'])[k])
            row=assess(name,variant,a[k],z,**kw)
            if row:
                results.append(row)
        cells.extend(broader(a[active],y.loc[active,CHECK[:6]],name))
        mask_coord.append((name,a[active],y[active]))
        print(name,len(results),flush=True)
    ra,dec=[np.concatenate([a[col].values for _,a,_ in mask_coord]) for col in ['ra','dec']]
    for r in [1.,3.,8.]:
        keep=good_caps('inpaint',ra,dec,r)&good_caps('sources',ra,dec,r)
        m=0
        for name,a,y in mask_coord:
            k=keep[m:m+len(a)]
            m+=len(a)
            row=assess(name,'clean'+str(int(r)),a[k],y[k])
            if row:
                results.append(row)
    pd.DataFrame(results).to_csv(OUT/'matched_checks.csv',index=False,float_format='%.12g')
    pd.DataFrame(cells).to_csv(OUT/'matched_grids.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()

