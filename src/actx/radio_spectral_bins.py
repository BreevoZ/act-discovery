"""Z74–75b. Unadjusted responses in joint spectral and flux cells for inspection."""
import numpy as np
from . import radio_fainter as f

s,d=f.s,f.d
CUTS=np.array([-np.inf,-1.2,-1.,-.85,-.7,-.5,-.25,0.,np.inf])


def deletion(parent,w,x):
    n=np.bincount(parent,weights=w)
    k=w.sum()
    if k==0 or n.max()==k:
        return np.full(x.shape[1],np.nan)
    sum_=f.q.grouped(x*w[:,None],parent,len(n))
    y=(sum_.sum(axis=0)-sum_)/(k-n)[:,None]
    return y.std(axis=0)*np.sqrt(len(n)-1.)


def profile(z,row,task,area,band,out):
    alpha=f.d.slope(z,row.index)[0]
    x=z['n_flux'][row.index]
    labels=['S_gap','S_on','S_off'] if task=='mask' else [
            'pair_Y_1','pair_T_1','pair_Y_0','pair_CIB_1','pair_triple_1']
    y=row.y[:,[row.names.index(k) for k in labels]]
    key,parent=np.unique(s.region(row.ra,6),return_inverse=True)
    bands=[(18.,30.)] if band=='faint' else [(30.,300.),(30.,70.),(70.,300.)]
    for low,high in bands:
        valid=(x>=low)&(x<high)
        total=0
        for j,(left,right) in enumerate(zip(CUTS[:-1],CUTS[1:],strict=True)):
            take=valid&(alpha>=left)&(alpha<right)
            n=take.sum()
            total+=n
            if not n:
                continue
            err=deletion(parent,take,y)
            result=dict(area=area,band=band,task=task,lower=low,upper=high,bin=j,
                      left=left,right=right,n=n,mean_F=x[take].mean(),mean_alpha=alpha[take].mean(),
                      median_alpha=np.median(alpha[take]),regions=len(key),
                      occupied=len(np.unique(parent[take])))
            for name,v,se in zip(labels,y[take].mean(axis=0),err,strict=True):
                out.append(dict(**result,term=name,value=v,se=se))
        if total!=valid.sum():
            raise ValueError('spectral bins')


def run():
    rec=[]
    for area in d.AREAS:
        z,raw=d.collect(area)
        for band in ['original','faint']:
            for task in f.KEYS:
                profile(z,f.rows(z,raw,band,'main',task),task,area,band,rec)
    f.write('bins',rec)
    print('joint flux and index bins',len(rec),flush=True)


if __name__=='__main__':
    run()
