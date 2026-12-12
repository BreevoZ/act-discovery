"""Evaluate the six Q redshift slice contrasts and optical, geographic and ACT diagnostics."""
import numpy as np
import pandas as pd
from .lrg_catalog import data,read
from .lrg_stats import CENTRAL,PRIMARY,frame,main_tests,influence
from .angular_analysis import compare,pairs,OUT
from .index_analysis import data as original
from .bridge_measure import atomic
from .fetch import DERIVED


def inputs():
    a,g,_,_,act=data(['cib4','baseline','polonly','curl','tsznull','y4'])
    a0,o,_,_=original()
    np.testing.assert_equal(a0.id.values,a.id.values)
    f=g[CENTRAL+['baseline_main','polonly_long','curl_long','tsznull_long','y4_long']].copy()
    f['core_y']=o.cib4_contrast
    f['outer_y']=o.cib4_a5
    f['dust']=o.dust_diff
    f['act10']=(act<10.).astype(float)
    x,t=read(a)
    return a,f,x,t


def main():
    a,f,x,t=inputs()
    out,fit,table,k=frame(a,x,t,f,'primary',full=True)
    p=main_tests(out)
    p.to_csv(OUT/'lrg_primary.csv',index=False,float_format='%.12g')
    out.to_csv(OUT/'lrg_stats.csv',index=False,float_format='%.12g')
    print(p[['quantity','n','active','blocks','mean','background','logM','logN','along',
             'resid','resid_se','resid_eff','resid_p','holm_6']].round(5).to_string(index=False),flush=True)
    fields=PRIMARY+CENTRAL
    y,C,z=influence(fit,table,fields)
    pd.DataFrame(C,index=fields,columns=fields).to_csv(OUT/'lrg_cov.csv',float_format='%.12g')
    atomic(DERIVED/'lrg_primary.npz',ids=a.id.values[k],index=k,cols=np.array(fields),V=C,y=y,
           score=z,values=table[fields].values,w=fit['w'])
    check=[out[out.quantity.isin(fields)]]
    orientation=[compare(fit,table,pairs(),'primary')]
    for tag,opt in [('raw',dict(weight=0)),('no_imaging',dict(weight=4)),('tiles3',dict(weight=3)),
                    ('swap',dict(guard=1)),('strict',dict(req8=.8,req30=.85)),
                    ('broad',dict(req8=.4,req30=.5)),('one',dict(parts=6)),('six',dict(parts=1)),
                    ('shift_grid',dict(offset=3.)),('blocks12',dict(width=12.,parts=6)),
                    ('bcg_S',dict(extra=('bcg','S'))),('north',dict(subset=a.dec.values>=0.)),
                    ('south',dict(subset=a.dec.values<0.)),('i',dict(subset=a.source.values==1)),
                    ('no_i',dict(subset=a.source.values==2)),('lo_z',dict(subset=a.z.values<=.9)),
                    ('hi_z',dict(subset=a.z.values>.9)),('low_mass',dict(subset=a.mass.values<1.5)),
                    ('high_mass',dict(subset=a.mass.values>=1.5)),('N9',dict(subset=a.Ngal.values>=9))]:
        result,model,obs,_=frame(a,x,t,f,tag,**opt)
        check.append(result[result.quantity.isin(fields)])
        orientation.append(compare(model,obs,pairs(),tag))
    pd.concat(check,ignore_index=True).to_csv(OUT/'lrg_checks.csv',index=False,float_format='%.12g')
    pd.concat(orientation,ignore_index=True).to_csv(OUT/'lrg_directions.csv',index=False,float_format='%.12g')
    print(orientation[0].round(4).to_string(index=False))


if __name__=='__main__':
    main()
