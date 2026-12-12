"""W3b2. Conditional sky power, transfer to optical orderings and exact permutation variance."""
from concurrent.futures import ThreadPoolExecutor
from time import monotonic
import numpy as np
import pandas as pd
from .tracer_pair import SETS,optical,OUT
from .tracer_sky import MOMENTS
from .conditional_analysis import design,covariance,holm,fieller
from .tracer_response import characterize,coupling
from .ucenter_data import setup,tiles
from .ucenter_kernel import sky_kernel,linear_variance


def eligible(q,local,minimum,weight='balanced',use_anchor=None):
    good=np.zeros(len(q),bool)
    for tile in local:
        ok,_=tile.select(minimum,weight,use_anchor)
        good[tile.target[ok]]=True
    loc=np.full(len(q),-1,int)
    loc[good]=np.arange(good.sum())
    return q[good].reset_index(drop=True),loc


def tile_moments(data,loc,net):
    p,f,x,anchor,target=data
    ix=loc[target]
    assert (ix>=0).all()
    nz=x[0].shape[1]
    weights=np.bincount(anchor,minlength=nz)
    alpha=weights/len(target)
    y=np.column_stack([(a@b)[np.arange(len(ix)),anchor] for a,b in zip(f,x)])
    V=[linear_variance(a,b,anchor,net[ix]) for a,b in zip(f,x)]
    K,var=sky_kernel(p,x,alpha)
    return dict(ix=ix,y=y,linear=np.array(V),K=K,projection=alpha@K,assignment=var,
                n=len(ix),pixels=p[0].shape[0],histogram=weights)


def summarize(q,d,h):
    y=np.full((len(q),2),np.nan)
    for u in h.values():
        y[u['ix']]=u['y']
    f=d.evaluate(pd.DataFrame(y,columns=['red','elg']))
    labels=np.array(list(h))
    w=np.array([u['n'] for u in h.values()])/len(q)
    np.testing.assert_allclose(w.sum(),1.)
    P=np.stack([u['projection'] for u in h.values()])
    K=w@P
    S=w[:,None]*(P-K)
    var=(w*w)@np.stack([u['assignment'] for u in h.values()])
    V=np.sum([u['linear'] for u in h.values()],axis=0)
    c=characterize(K,S)
    g=pd.DataFrame(S,index=labels,columns=MOMENTS)
    G=g.join(pd.DataFrame(f.scores,index=f.block,columns=['red','elg']),how='outer').fillna(0.)
    A=G[MOMENTS].values
    T=G[['red','elg']].values
    pairs=coupling(K,A,f.mean,T)
    kind,l,r=fieller(*f.mean,f.cov,len(f.block))
    row=dict(**d.meta,**c,regions=len(h),pixels=sum(u['pixels'] for u in h.values()),
             dm=d.net@q.logM.values,dB=d.net@q.bcg.values,dz=d.net@q.z.values,
             red=f.mean[0],red_se=f.se[0],elg=f.mean[1],elg_se=f.se[1],
             gap=f.mean[0]-f.mean[1],gap_se=np.sqrt(covariance(f.scores[:,0]-f.scores[:,1])),
             kind=kind,lo=l,hi=r,red_null_se=np.sqrt(V[0]),elg_null_se=np.sqrt(V[1]),
             rr_null_se=np.sqrt(var[0]),re_null_se=np.sqrt(var[1]),ee_null_se=np.sqrt(var[2]))
    fields=G.rename_axis('block').reset_index()
    fields['n']=[h[k]['n'] for k in fields.block]
    fields['pixels']=[h[k]['pixels'] for k in fields.block]
    return row,pairs,fields


def fit(q,local,minimum=10,weight='balanced',use_anchor=None,workers=4):
    t,loc=eligible(q,local,minimum,weight,use_anchor)
    d=design(t)
    def one(tile):
        data=tile.matrices(minimum,weight,use_anchor)
        return None if data is None else tile_moments(data,loc,d.net)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        h={b.block:u for b,u in zip(local,pool.map(one,local)) if u is not None}
    return summarize(t,d,h)


def surveys():
    yield 'field',256,[('field',10,{}),('loose',1,{}),('five',5,{}),('twenty',20,{}),
                       ('forty',40,{}),('raw',10,dict(weight='raw'))]
    yield 'field',128,[('coarse',10,{})]
    yield 'outer',256,[('outer',2,{})]
    yield 'far',256,[('far',30,{})]


def main():
    start=monotonic()
    a=optical()
    all_rows=[]
    couplings=[]
    fields=[]
    for tag in SETS:
        q,c,z0=setup(a,tag)
        for ring,res,variants in surveys():
            local=tiles(q,c,z0,ring,res)
            if ring=='field' and res==256:
                low=z0<round(sum(SETS[tag][2:])*.5,6)
                variants+=[('lower',10,dict(use_anchor=low)),('upper',10,dict(use_anchor=~low))]
            for label,minimum,kwargs in variants:
                key=dict(survey=tag,case=label,ring=ring,nside=res,minimum=minimum)
                r,s,v=fit(q,local,minimum,**kwargs)
                all_rows.append(dict(**key,**r))
                couplings.extend(dict(**key,**z) for z in s)
                fields.append(v.assign(**key))
                print(tag,label,r['support'],round(r.get('rho',np.nan),3),
                      round(r.get('rho_se',np.nan),3),round(r['det_t'],2),round(monotonic()-start,2),flush=True)
            del local
    f=pd.DataFrame(couplings)
    k=f.case=='field'
    assert k.sum()==4
    f.loc[k,'holm']=holm(f.loc[k,'p'].values)
    for name,v in dict(moments=pd.DataFrame(all_rows),response=f,scores=pd.concat(fields)).items():
        v.to_csv(OUT/f'ucenter_{name}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
