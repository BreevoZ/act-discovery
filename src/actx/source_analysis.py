"""P4. Compare selection by source masks to nearby displaced masks."""
from time import monotonic
import numpy as np
import pandas as pd
from .current_masks import data,read,common_sample,SHIFTS,FILE,RADII,KEYS
from .source_test import gradients,summary,regress,CENTRAL,adjust,OUT
from .index_analysis import data as original


def masks(a,ok):
    current,displaced=read(a,ok)
    audit=[]
    with np.load(FILE) as src:
        for k in KEYS:
            diff=src[k+'_diff'].item()
            changed=(current[(k,17)]!=a[k[:-1]].values).sum()
            if diff==0:
                assert changed==0
            audit.append(dict(map=k,different_pixels=diff,excluded_pixels=src[k+'_holes'].item(),changed_17=changed))
    current['legacy',17]=(a.inpaint&a.sources).values
    return current,displaced,pd.DataFrame(audit)


def selection(a,passed):
    h=pd.DataFrame({f'{k}_{r}':v.astype(float) for (k,r),v in passed.items()})
    r=gradients(regress(a,h),h,'pass')
    r['fraction']=h.mean().values
    return r


def main():
    start=monotonic()
    a,g,_,_,act=data(['cib4','baseline','y4','tsznull','polonly'])
    a0,o,_,_=original()
    np.testing.assert_equal(a.id.values,a0.id.values)
    f=g[CENTRAL+['y4_long','tsznull_long','polonly_long','baseline_main']].copy()
    for key in ['cib4_contrast','y4_contrast','tsznull_contrast','dust_diff']:
        f[key]=o[key]
    f['act_10']=(act<10.).astype(float)
    ok=common_sample(a)
    passed,displaced,audit=masks(a,ok)
    audit.to_csv(OUT/'source_masks.csv',index=False)
    sel=selection(a,passed)
    sel.to_csv(OUT/'source_selection.csv',index=False,float_format='%.12g')
    print(sel[['quantity','fraction','logM','logM_se','logN','logN_se','gradient_p']].round(5),flush=True)
    output=[]
    for (kind,r),v in passed.items():
        print(kind,r,'pass',v.sum(),'excluded',(~v).sum(),flush=True)
        output.append(summary(a,f,v,kind,r,detailed=True))
    test,direction,coefs=[pd.concat(x,ignore_index=True) for x in zip(*output)]
    test=adjust(test)
    print(test[test.holm_16.notna()][['radius','quantity','passed','fail_used','logM','logM_se',
                                       'logN','logN_se','gradient_p','holm_16','pass_long_q']].round(6).to_string(index=False))
    for t,key in zip([test,direction,coefs],['differences','directions','gradients']):
        t.to_csv(OUT/f'source_{key}.csv',index=False,float_format='%.12g')
    shifts=[]
    for k in RADII:
        for delta,flag in zip(np.r_[0.,SHIFTS],np.vstack([passed['joint',k][ok],displaced[k]])):
            shifts.append(summary(a[ok],f.loc[ok,CENTRAL],flag,'joint',k,disp=delta))
        print(k,'arcmin',round(monotonic()-start,1),'s',flush=True)
    dis=pd.concat(shifts,ignore_index=True)
    dis.to_csv(OUT/'source_displacements.csv',index=False,float_format='%.12g')
    print('displaced range')
    print(dis[dis['shift']!=0].groupby('radius').pass_long_q.agg(['mean','min','max']))
    print('at zero')
    print(dis[dis['shift']==0].groupby('radius').pass_long_q.first())


if __name__=='__main__':
    main()
