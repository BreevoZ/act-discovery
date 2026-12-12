"""V5b. Ratios and differences of *signed* radial predictions, not matter fractions."""
import numpy as np
import pandas as pd
from .ratios import fieller
from .tomo_analysis import OUT


def main():
    t=pd.read_csv(OUT/'tomo_parts.csv')
    v=pd.read_csv(OUT/'tomo_part_cov.csv')
    sub=t[(t.model=='base')&(t.band=='long')&(t.base=='ref')]
    group=['area','cohort','ordering']
    out=[]
    for (area,label,order),x in sub.groupby(group):
        c=v[(v.area==area)&(v.cohort==label)&(v.ordering==order)].set_index('term')
        columns=list(c.index)
        G=c[columns].values
        d=x.set_index('quantity').loc[columns]
        np.testing.assert_allclose(G.diagonal(),d.se.values**2,rtol=1.e-8)
        np.testing.assert_allclose(G,G.T,atol=1.e-14)
        blocks=int(d.blocks.iloc[0])
        j=columns.index('predicted')
        for parts in [['near'],['separated'],['separated','tail'],['field'],['center','inner'],['projected']]:
            vec=np.array([float(key in parts) for key in columns])
            L=np.stack([vec,np.eye(len(vec))[j]])
            Q=L@G@L.T
            m,t0=L@d.value.values
            typ,left,right=fieller(m,t0,Q,blocks)
            one=np.array([1.,-1.])
            two=np.array([2.,-1.])
            out.append(dict(area=area,cohort=label,ordering=order,terms='+'.join(parts),
                            n=d.n.iloc[0],part=m,part_se=np.sqrt(Q[0,0]),total=t0,total_se=np.sqrt(Q[1,1]),
                            remaining=t0-m,remaining_se=np.sqrt(one@Q@one),
                            dominance=2.*m-t0,dominance_se=np.sqrt(two@Q@two),
                            ratio=m/t0,kind=typ,lo=left,hi=right,reference_cells=blocks))
    r=pd.DataFrame(out)
    print(r[(r.area=='both_ref')&(r.ordering=='M_at_B')].round(6).to_string(index=False))
    r.to_csv(OUT/'tomo_ratios.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
