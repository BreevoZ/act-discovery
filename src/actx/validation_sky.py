"""Fresh control apertures disjoint from the original host's weight training bank."""
import argparse
import numpy as np
import pandas as pd
from .measure import read_sample
from .sky_noise import positions
from .closure import sky,product
from .closure_result import J,extract,evaluate
from .closure_checks import near_act
from .fetch import ROOT,DERIVED
from .inference import ratio_se,group_sum,random_sign_p


def prepare(a):
    # 95+4*12=143 arcmin. Keep a larger separation to avoid shared pixels within each host.
    ra,dec,inside=positions(a,n=32,seed=511303,lo=150,hi=225)
    np.savez(DERIVED/'independent_positions.npz',detuid=np.asarray(a.DETUID,dtype=str),ra=ra,dec=dec,ok=inside)
    sky(independent=True)


def assess(a):
    data=np.load(DERIVED/'closure_result.npz')
    off=np.load(DERIVED/'independent_positions.npz')
    bank=np.load(DERIVED/'independent_sky.npz')
    assert np.array_equal(a.DETUID,bank['detuid']) and np.array_equal(a.DETUID,off['detuid'])
    keep=a.DETUID.isin(data['detuid']).values
    b=a[keep]
    assert np.array_equal(b.DETUID,data['detuid'])
    w,t,p=data['weight'],data['t'][:,J],data['p']
    sky=bank['g'][:,keep]
    base=off['ok'][:,keep]
    blank=np.concatenate([product(sky[:,j:j+90])[:,:,J] for j in range(0,len(b),90)],axis=1)
    f=extract(b)[1]
    rows=[]
    for cut in [np.inf,15,8,5]:
        good=base.copy()
        if np.isfinite(cut):
            good&=~near_act(off['ra'][:,keep],off['dec'][:,keep],cut,2*b.theta.values+5)
        sel=good.sum(axis=0)>=8
        control=np.nanmean(np.where(good[:,sel],blank[:,sel],np.nan),axis=0)
        raw,correct=evaluate(f[sel],sky[:,sel],good[:,sel])
        block=b.block.values[sel]
        for name,val in [('blank',control),('corrected',correct[:,J]),('raw',raw[:,J])]:
            r=val*p[sel].conj()
            v,e=ratio_se(w[sel]*r.real,w[sel]*t[sel],block)
            q,sq=ratio_se(w[sel]*r.imag,w[sel]*t[sel],block)
            prob=random_sign_p(group_sum(w[sel]*r.real,block),99999,1135)
            rows.append(dict(name=name,exclude=cut,n=sel.sum(),n_sky=good[:,sel].sum(),value=v,se=e,
                             cross=q,cross_se=sq,p=prob))
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/validation_sky.csv',index=False,float_format='%.10g')
    print(out.round(5).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--reuse',action='store_true')
    args=p.parse_args()
    a=read_sample()
    if not args.reuse:
        prepare(a)
    assess(a)
