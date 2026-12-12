"""X3d. Apply equal spectral-search penalties to curl, frequency and reconstruction controls."""
import numpy as np
import pandas as pd
from .planck_fourier import read,NULLS,COHORTS,ORDERS,grid
from .planck_window import OUT,ORDER
from .planck_scan import suite,simulations,calibrate_by_family
from .planck_signs import merge_blocks

SEED=5571238
DRAWS=49999


def matrix(width=6.,off=0.):
    v=[read(k,'joint')[::2] for k in COHORTS]
    b=np.unique(np.concatenate([g for g,_ in v]))
    blocks=merge_blocks(b,width,off)
    a,ix=np.unique(blocks,return_inverse=True)
    r=np.zeros((len(a),len(ORDER),len(NULLS),v[0][-1].shape[-1]))
    for j,(labels,y) in enumerate(v):
        h=j*len(ORDERS)
        np.add.at(r[:,h:h+len(ORDERS)],ix[np.searchsorted(b,labels)],y)
    return a,r


def run():
    blocks,M=matrix()
    ref=pd.read_csv(OUT/'pr4_fields.csv').query('area=="joint"').set_index(['sample','ordering','field'])
    v=M.sum(axis=0)@grid()['long']
    for j,case in enumerate(ORDER):
        for k,name in [(0,'curl_long_beam'),(1,'diff_f150_f090_long_beam'),(3,'TT_PP'),(4,'MV_mf')]:
            np.testing.assert_allclose(v[j,k],ref.loc[(*case,name),'value'],atol=1.e-10)
    meta,h,loc=suite(M,NULLS,subtract=False)
    q=simulations(h,DRAWS,SEED)
    print('signs',len(blocks),len(h),flush=True)
    out=calibrate_by_family(q,meta).assign(seed=SEED,draws=DRAWS)
    print(out.nsmallest(6,'p').round(6).to_string(index=False))
    print(out[(out.direction=='M')&(out.band=='330')].round(6).to_string(index=False))
    out.to_csv(OUT/'pr4_null_scan.csv',index=False,float_format='%.12g')
    loc.to_csv(OUT/'pr4_null_local.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
