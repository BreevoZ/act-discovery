"""W3b1. Estimate residual split-fraction correlation when the positions carry no redshift signal."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .tracer_sky import (setup,points,neighbors,window,RINGS,split_weights,halves,moments,atomic,
                         FOLDER,SETS,MOMENTS,optical)
from .tracer_response import read,sky,characterize,settings,OUT

LABELS=['field','populated','dense']
REPS=48


def random_cell(block,h,gals,z0,reps=REPS):
    limits=RINGS['field']
    files=[window(neighbors(h.ra.values,h.dec.values,g,limits[1]),limits) for g in gals]
    values=[]
    rng=[np.random.default_rng([28193,block,j]) for j in range(2)]
    for _ in range(reps):
        x=[]
        for i,g in enumerate(gals):
            v=split_weights(g.z.values,g['unique'].values,z0,rng[i],1,True)
            x.append(halves(files[i],v))
        values.append([moments(*x,bound)[...,0,:] for bound in (0.,3.,8.)])
    return np.stack(values,axis=-2)


def generate(a,tag):
    start=monotonic()
    c,regions,z0=setup(a,tag)
    catalogs=[t.groupby('region').indices for t in c]
    h=points(256,regions)
    idx=h.groupby('region').indices
    def one(block):
        g=[t.iloc[v[block]] for t,v in zip(c,catalogs)]
        return random_cell(block,h.iloc[idx[block]],g,z0)
    ret=[]
    with ThreadPoolExecutor(max_workers=5) as pool:
        for j,v in enumerate(pool.map(one,regions)):
            ret.append(v)
            if j%40==39:
                print(tag,j+1,round(monotonic()-start,1),flush=True)
    result=np.stack(ret,axis=1)
    atomic(FOLDER/f'sky_permuted_{tag}.npz',values=result,fields=MOMENTS,regions=regions,z0=z0,labels=LABELS)
    print(tag,result.shape,round(monotonic()-start,1),flush=True)
    return result


def check(a,tag):
    v,n,pix,regions,z0=read(tag,256)
    shu=generate(a,tag)
    rows=[]
    trials=[]
    for i,label in enumerate(LABELS):
        k=list(settings(256)).index(label)
        K,H,size=sky(v[k],n[k])
        J,F,count=sky(shu[i],n[k])
        vals=np.stack([sky(shu[i,...,t:t+1,:],n[k])[0] for t in range(REPS)])
        valid=(size+count)>0
        base=characterize(K,H[size>0])
        perm=characterize(J,F[count>0])
        corrected=characterize(K-J,(H-F)[valid])
        for j,m in enumerate(MOMENTS[:3]):
            rows.append(dict(survey=tag,case=label,term=m,signal=K[j],se=base[m+'_se'],
                      permuted=J[j],permuted_se=perm[m+'_se'],shuffle_std=vals[:,j].std(ddof=1),
                      corrected=K[j]-J[j],corrected_se=corrected[m+'_se'],
                      rho=base.get('rho'),rho_corrected=corrected.get('rho'),rho_corrected_se=corrected.get('rho_se'),
                      det_t=base['det_t'],det_t_corrected=corrected['det_t']))
        for j,x in enumerate(vals):
            trials.append(dict(survey=tag,case=label,trial=j,**dict(zip(MOMENTS,x))))
    return rows,trials


if __name__=='__main__':
    a=optical()
    results=[check(a,t) for t in SETS]
    for name,j in [('bias',0),('permutation',1)]:
        pd.DataFrame([r for item in results for r in item[j]]).to_csv(
            OUT/f'tracer_{name}.csv',index=False,float_format='%.12g')
