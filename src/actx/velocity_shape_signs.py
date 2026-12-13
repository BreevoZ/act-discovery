"""Z17b. Continuous supremum over regional signs on original and merged LRG regions."""
import numpy as np
import pandas as pd
from . import velocity_shape as a,profile_sign as s
from .compact import write_csv
from .inference import holm

SEED=179785


def experiments(z):
    for part in a.d.PARTS:
        for width,offset in a.GEO:
            b,n,x=a.group(z,part,width,offset)
            seed=SEED+int(width+offset*50)
            exact=len(n)<=17
            draws=(131071 if part=='all' else 32767) if width==6. else 8191
            for name,k,j,h in a.cases(False):
                if name not in a.MAIN:
                    continue
                raw=a.select(x,k,j,h)
                row=dict(test=name,part=part,width=width,offset=offset,regions=len(n),
                         galaxies=n.sum(),dimension=raw.shape[2],exact=exact,seed=seed,
                         available=len(n)>np.prod(raw.shape[1:]))
                if row['available']:
                    if j is not None:
                        res=s.supremum(raw,draws,seed,exhaustive=exact,
                                        tolerance=0 if exact else 6)
                    else:
                        res=s.point(raw[:,0],draws,seed,exhaustive=exact)
                    if res['p_high']<res['p_low'] or res['p_low']<=0.:
                        raise ValueError('interval')
                    row.update(res)
                if width==6.:
                    print(name,part,row['p_low'],row['p_high'],row['evaluations'],flush=True)
                yield row


def run():
    z=a.d.load('lrg')
    tab=pd.DataFrame(experiments(z))
    primary=(tab.part=='all')&(tab.width==6.)
    if len(tab[primary])!=4 or not tab[primary].available.all():
        raise ValueError('missing result')
    tab.loc[primary,'adjusted_upper']=holm(tab.loc[primary,'p_high'].values)
    write_csv(a.OUT/'velocity_shape_signs.csv',tab)


if __name__=='__main__':
    run()
