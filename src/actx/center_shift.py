"""Q2. Shift the paired counts onto the same displaced, covered directions for both redshifts."""
import pandas as pd
import numpy as np
from .center_analysis import inputs,combined,TESTS,OUT
from .lrg_catalog import Sky,coverage,keep,EDGES
from .lrg_stats import excess,projected,regress,RINGS,PRIMARY,MAIN
from .mark_shifts import SHIFTS


def main():
    a,f,x,t=inputs()
    j,b,y,ok,_=combined(a,f,x,t)
    sk=Sky()
    edges=EDGES[:8]
    g=b[ok].reset_index(drop=True)
    out=[]
    for dra in SHIFTS:
        X=sk.counts(g,delta=dra,edges=edges)
        Y=sk.counts(g.assign(z=g.zs),delta=dra,edges=edges)
        keep0=keep(coverage(X,edges))
        np.testing.assert_array_equal(keep0,keep(coverage(Y,edges)))
        r={k:RINGS[k] for k in MAIN}
        h,p=[excess(v,t,edges=edges,rings=r,both=False)[0] for v in (X,Y)]
        off=pd.concat([h.add_prefix('photo_'),p.add_prefix('spec_'),(h-p).add_prefix('change_')],axis=1)
        for label,d in [('matched',y[ok].reset_index(drop=True)),('shift',off)]:
            cols=TESTS+['spec_in_near','spec_out_near']
            val=d.loc[keep0,cols]
            result=projected(regress(g[keep0],val),val,label)
            out.append(result.assign(displacement=dra))
    result=pd.concat(out,ignore_index=True)
    result.to_csv(OUT/'center_shifts.csv',index=False,float_format='%.12g')
    print(result.groupby(['variant','quantity']).resid_t.agg(['min','max','mean']).round(3))


if __name__=='__main__':
    main()
