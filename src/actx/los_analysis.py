"""R1. Independent northern contrasts on a spectroscopic line of sight."""
import numpy as np
import pandas as pd
from .los_measure import read,fields,NAMES,ANGULAR
from .angular_analysis import regress,compare,OUT
from .lrg_stats import projected,holm,PERP,PARALLEL
from .lrg_catalog import coverage,keep
from .bridge_measure import atomic
from .fetch import DERIVED

PAIRS=[(r+'_tight',r+'_separated') for r in ['in','out','core']]
PAIRS+=[('core_tight','in_tight'),('core_tight','in_separated'),('core_tight','out_separated')]


def test(a,f,variant,**options):
    fit=regress(a,f,**options)
    estimates=projected(fit,f,variant)
    other=compare(fit,f,PAIRS,variant)
    return estimates,other,fit


def primary(estimates,other):
    t=estimates.set_index('quantity')
    out=[]
    for key,axis in [('in_tight','along'),('in_separated','resid'),('out_separated','resid')]:
        row=t.loc[key]
        out.append(dict(test=key+'_'+axis,n=row.n,blocks=row.blocks,estimate=row[axis],
                        se=row[axis+'_se'],p=row[axis+'_p'],correct_sign=row[axis]>0))
    q=other.iloc[0]
    assert (q['first'],q['second'])==PAIRS[0]
    out.append(dict(test='common',n=q.n,blocks=q.blocks,estimate=q.common_q,
                    p=q.common_p,correct_sign=True))
    df=pd.DataFrame(out)
    df['holm_4']=holm(df.p)
    return df


def evaluate(b,x,t):
    g=fields(x,t)
    g['error']=b.disp.values
    g['abs_error']=b.disp_abs.values
    g['guard8']=b.guard8.values
    g['guard30']=b.guard30.values
    n=b.north.values
    h,d,r=test(b[n],g[n],'north')
    p=primary(h,d)
    print('Northern contrasts')
    print(p.round(7).to_string(index=False),flush=True)
    p.to_csv(OUT/'los_primary.csv',index=False,float_format='%.12g')
    terms=['in_tight','in_separated','out_tight','out_separated','core_tight','core_separated']
    cols=g.columns.get_indexer(terms)
    atomic(DERIVED/'los_primary.npz',ids=b[n].id.values,quantities=np.array(terms),w=r['w'],
           score=r['score'].reshape(r['blocks'],len(g.columns),2)[:,cols],B=r['B'][cols])
    info=[h]
    row=[d]
    h,d,_=test(b[~n],g[~n],'q2')
    info.append(h)
    row.append(d)
    pd.concat(info,ignore_index=True).to_csv(OUT/'los_stats.csv',index=False,float_format='%.12g')
    cols=[r+'_'+s for r in ['in','out','core','edge'] for s in ['tight','adjacent','separated','distant','far']]
    robust=[]
    for name,mask,opt in [('north',n,{}),('q2',~n,{}),('north_low',n&(b.mass<1.),{}),
                          ('north_high',n&(b.mass>=1.),{}),('north_i',n&(b.source==1),{}),
                          ('north_no_i',n&(b.source==2),{}),('lo_z',n&(b.z<=.9),{}),('hi_z',n&(b.z>.9),{}),
                          ('both_z',n,dict(extra=('zs','disp_abs'))),
                          ('n9',n&(b.Ngal>=9),{}),('one',n,dict(parts=6)),('six',n,dict(parts=1)),
                          ('mixed',n,dict(extra=('bcg','S'))),('wide',n,dict(width=12.,parts=6)),
                          ('shift_grid',n,dict(offset=3.)),('strict',n&(b.guard8>=.8)&(b.guard30>=.85),{}),
                          ('low_error',n&(abs(b.disp)<.025),{}),('interior',n&b.zs.between(.5,.99),{}),
                          ('all',np.ones(len(n),bool),{})]:
        u,d,_=test(b[mask],g.loc[mask,cols],name,**opt)
        robust.append(u)
        if name not in ('north','q2'):
            row.append(d)
    for key,w,bg in [('raw',0,1),('three_tiles',3,1),('no_imaging',4,1),('alternate_random',1,2)]:
        use=n if bg==1 else n&keep(coverage(x,ANGULAR,guard=1))
        f0=fields(x[use],t,weight=w,back=bg,signed=False)
        u,d,_=test(b[use],f0[cols],key)
        robust.append(u)
        row.append(d)
    pd.concat(row,ignore_index=True).to_csv(OUT/'los_angles.csv',index=False,float_format='%.12g')
    pd.concat(robust,ignore_index=True).to_csv(OUT/'los_checks.csv',index=False,float_format='%.12g')
    print('Q2 comparison')
    print(primary(info[1],row[1]).round(7).to_string(index=False))


if __name__=='__main__':
    evaluate(*read())
