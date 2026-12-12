"""V5. Transfer stability, split-tracer checks and sensitivity to calibration geometry."""
import numpy as np
import pandas as pd
from .tomo_analysis import sample,prepared,calibrations,summary,TARGETS,OUT
from .tomo_fit import gain,predict
from .tomo_maps import read
from .trace_analysis import designs
from .lensing import mask_values


def variants(a,b):
    yield 'base',{}
    for key in ['polonly','tonly','curl','diff_f150_f090','cibdeproj']:
        yield key,dict(name=key)
    for i,name in [(0,'raw'),(3,'tiles'),(4,'uniform')]:
        yield name,dict(choice=i)
    for band in ['low','middle','both']:
        yield 'band_'+band,dict(band=band)
    yield 'cross_gram',dict(correct=True)
    yield 'two_cross',dict(correct=True,band='both')
    yield 'all_sky',dict(in_sample=True)
    yield 'no_buffer',dict(buffer=0.)
    yield 'buffer30',dict(buffer=30.)
    for split in ['first','second','null']:
        yield 'split_'+split,dict(split=split)
    yield 'deep_cal',dict(train=b.extended.values>.99)
    yield 'good_cal',dict(train=((b.guard8>=.8)&(b.guard30>=.85)).values)
    yield 'deep_both',dict(train=b.extended.values>.99,deep=True)
    yield 'good_both',dict(train=((b.guard8>=.8)&(b.guard30>=.85)).values,cover=True)


def main():
    a,b,u=read()
    rows=[]
    risks=[]
    n=len(a)
    block=u.block.values
    for name,config in variants(a,b):
        param={k:config[k] for k in ['in_sample','buffer'] if k in config}
        inputs={k:config[k] for k in ['choice','band','train','split','name'] if k in config}
        X,y,good,fit,diff=prepared(a,u,**inputs)
        if config.get('deep',False):
            good&=(mask_values('baseline',a.ra.values,a.dec.values,[60.])[1]>.99)
        if config.get('cover',False):
            good&=(a.guard8>=.8).values&(a.guard30>=.85).values
        cal=calibrations(u,X,y,config.get('correct',False),fit,diff,**param)
        meta=dict(variant=name,lambda_min=cal.eigen.min(),min_points=np.min(cal.train@cal.counts))
        risks.append(dict(**meta,region='calibration',**gain(cal,block[fit],X[fit],y[fit])))
        for label in TARGETS:
            k=sample(a,label)&good
            z=X[:n][k]
            target=a[k].reset_index(drop=True)
            truth=y[:n][k]
            risks.append(dict(**meta,region=label,**gain(cal,block[:n][k],z,truth)))
            for o,d in designs(target,ranks=['M','M_at_B','B_at_M']):
                f=predict(cal,d,target,z,truth)
                row=dict(**meta,cohort=label,ordering=o,n=len(target),pairs=d.meta['pairs'],**summary(f))
                rows.append(row)
                if o=='M_at_B':
                    print(name,label,k.sum(),round(1e3*row['pred'],3),round(row['pred_t'],2),
                          round(1e3*row['remaining'],3),round(row['remaining_t'],2),flush=True)
    pd.DataFrame(rows).to_csv(OUT/'tomo_checks.csv',index=False,float_format='%.12g')
    pd.DataFrame(risks).to_csv(OUT/'tomo_risks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
