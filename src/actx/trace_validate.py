"""V3. Independent spherical angular count verification using a tree on sub-sampled centers."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import angular_separation
from .trace_analysis import mask,table,load,CUTS,EDGES,OUT
from .lrg_catalog import catalog,summarize
from .robustness import xyz
from .geometry import ARCMIN


def independent(a,rows,choice=1):
    """All radial and spectral bins. Tree only selects candidates, atan2 gives actual separation."""
    out=np.zeros((len(a),2,len(EDGES),len(CUTS)+1,2))
    tree=cKDTree(xyz(a.ra.values,a.dec.values))
    for k in range(0,len(rows),160000):
        r=rows[k:k+160000]
        r=r[r[:,5]<2]
        src=cKDTree(xyz(r[:,0],r[:,1]))
        t=tree.sparse_distance_matrix(src,1.001*ARCMIN*EDGES[-1],output_type='ndarray')
        if not len(t):
            continue
        i,j=t['i'],t['j']
        theta=angular_separation(np.deg2rad(a.ra.values[i]),np.deg2rad(a.dec.values[i]),
                                 np.deg2rad(r[j,0]),np.deg2rad(r[j,1]))/ARCMIN
        valid=theta<EDGES[-1]
        i,j=i[valid],j[valid]
        x=r[j]
        delta=(x[:,2]-a.ref.values[i])/(1.+a.ref.values[i])
        b=(theta[valid,None]>=EDGES[None,:]).sum(axis=1)
        z=(abs(delta)[:,None]>=CUTS[None,:]).sum(axis=1)
        inds=(i,x[:,5].astype(int),b,z,(delta>=0.).astype(int))
        np.add.at(out,inds,x[:,3] if choice==1 else np.ones(len(i)))
    return out


def main():
    a=table()
    keep=mask(a,'spec')|mask(a,'photo')
    rng=np.random.default_rng(170082)
    ids=np.sort(rng.choice(np.flatnonzero(keep),1024,replace=False))
    raw=catalog()
    weights=summarize(raw)
    q=a.iloc[ids]
    r=independent(q,raw)
    x,ratio=load(a)
    values=x[ids]
    np.testing.assert_allclose(values,r,rtol=2.e-14,atol=2.e-11)
    np.testing.assert_allclose(ratio,weights[0,1]/weights[1,1])
    rows=[]
    for typ in ['spec','photo']:
        for g in [0,1]:
            i=mask(q,typ)
            v,d=values[i,g],r[i,g]
            rows.append(dict(cohort=typ,catalog='galaxy' if g==0 else 'background',n=i.sum(),values=v.size,
                             nonzero=(v>0).sum(),total=v.sum(),max_diff=abs(v-d).max(),
                             squared=((v-d)**2).sum(),seed=170082))
    pd.DataFrame(rows).to_csv(OUT/'trace_verify.csv',index=False,float_format='%.12g')
    print(pd.DataFrame(rows).to_string(index=False))


if __name__=='__main__':
    main()
