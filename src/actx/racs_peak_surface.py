"""Z113. Two-dimensional interpolation diagnostic for the measured loss."""
import itertools
import numpy as np
import pandas as pd
from . import racs_peak_bands as b

GRID=np.arange(-.5,1.501,.25)


def surface(v,y):
    ra=v.ra.values
    fold=b.d.s.s.region(ra,18)%5
    keep=np.ones(len(y),bool)
    rows=[]
    for low,mid in itertools.product(GRID,repeat=2):
        mat=b.mixed(v,low,mid)
        eta,_=b.f.predict([mat],y,fold,keep)
        loss=b.f.losses(eta,y)[:,0]
        for g in [-1,*np.unique(fold)]:
            q=fold==g if g>=0 else keep
            val=loss[q].mean(axis=0)
            rows.append(dict(low=low,mid=mid,fold=g,n=q.sum(),events=int(y[q].sum()),
                         log=val[0],brier=val[1],prediction=val[2]))
    t=pd.DataFrame(rows)
    ref=t[(t.low==0)&(t.mid==0)].set_index('fold')
    for key in ['log','brier']:
        t[key+'_gain']=1000.*(ref.loc[t.fold,key].values-t[key])
    return t


def run():
    w=b.a.collect(True)
    r=pd.read_csv(b.ROOT/'results/racs_peak_bands_fold.csv')
    def one(area):
        tab=surface(*b.a.sky(w,area))
        for model,(low,mid) in b.STATES.items():
            observed=tab[(tab.low==low)&(tab.mid==mid)]
            original=r[(r.model==model)&(r.area==area)]
            for k in ['fold','n','events','log','brier','prediction']:
                np.testing.assert_allclose(observed[k],original[k],atol=1.e-9)
        return tab.assign(area=area)
    with b.ThreadPoolExecutor(max_workers=2) as pool:
        data=pd.concat(list(pool.map(one,b.a.AREAS)),ignore_index=True)
    full=data[data.fold==-1]
    print(full.loc[full.groupby('area').log.idxmin()].to_string(index=False))
    b.write_csv(b.ROOT/'results/racs_peak_surface.csv',data)


if __name__=='__main__':
    run()
