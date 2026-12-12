"""Differences on identical hosts and identical sky blocks, retaining covariance."""
import numpy as np
import pandas as pd
from .fetch import ROOT,DERIVED
from .measure import read_sample,load,annulus,PRIMARY,mask_extrema
from .inference import weight,phase,ratio_se,group_sum,block_draws
from .confirm import quantities
from .photons import centers


def observed(df,c):
    v=annulus(c)
    for m,name in enumerate(PRIMARY,1):
        yield name,(v[:,m]*phase(df,name).conj()).real,weight(df)
    for key,z,w,den in quantities(df,c):
        yield key,z.real,w


def usable(a,center,act=None):
    if center=='act':
        cra=act.act_ra.to_numpy()
        cdec=act.act_dec.to_numpy()
        ok=act.near_ACT.to_numpy()&(act.distance_arcmin.to_numpy()<=.5*a.theta.to_numpy())
    else:
        b=centers(a,center)
        cra,cdec=b.cra.values,b.cdec.values
        ok=b.center_shift.to_numpy()<=.5
    good=ok.copy()
    good[ok]=mask_extrema('mask',cra[ok],cdec[ok],2*a.theta.to_numpy()[ok])[:,0]>.99
    return good


def main():
    a=read_sample()
    act=pd.read_csv(DERIVED/'crossmatch.csv',float_precision='round_trip')
    assert np.array_equal(act.DETUID,a.DETUID)
    rows=[]
    c=load('y',a)
    for key in ['cib','cib2','y4','cib4','y_detect','y_cubic','y_opt','y_bcg','y_act']:
        good=np.ones(len(a),bool)
        if key in ('y_opt','y_bcg','y_act'):
            good=usable(a,key[2:],act)
        if key in ('y4','cib4'):
            good=act.v4_clean.values
        b=a[good]
        block=b.block.values
        other=load(key,a)[good]
        for (name,v,w),(label,z,u) in zip(observed(b,c[good]),observed(b,other)):
            assert name==label and np.array_equal(u,w)
            x,sx=ratio_se(w*v,w,block)
            y,sy=ratio_se(w*z,w,block)
            dx,sd=ratio_se(w*(z-v),w,block)
            terms=group_sum(np.column_stack((w*(z-v),w)),block)
            boot=block_draws(terms,draws=9999,seed=30310,sign=False)
            lo,hi=np.quantile(boot[:,0]/boot[:,1],[.025,.975])
            rows.append(dict(variant=key,template=name,n=len(b),base=x,base_se=sx,
                             alternative=y,alternative_se=sy,delta=dx,delta_se=sd,low=lo,high=hi))
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/paired.csv',index=False,float_format='%.10g')
    print(out[out.template.isin(['SLOSH','ELLIPTICITY','scalar'])].round(4).to_string(index=False))


if __name__=='__main__':
    main()
