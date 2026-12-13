"""Z13. Weighted regional moments and exact stratum slopes for sparse quartets."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import quartet as q,quartet_data as d,cmass_moments as cm
from .width_moments import identify
from .geometry import ARCMIN

Y='y4_4.5'
T='tsznull_4.5'
MARKS=['A','win','H','P6']
VARIANTS=['main','equal','isolated','rich','wide','strict','outside','singlecell',
          'r1','r2','r3','local','away','within','thirdH1','thirdH2','thirdH3']
DEPEND=[f'{k}_{r:g}' for r in d.RADII for k in d.va.COLUMNS]+[
    'act','clip','central','cib_change','triple_change']
CONTROLS=[f'edge{j}' for j in range(6)]+['gap','center','R','m','N','mean_weight','ntile',
    'north','assignment','v2','R2','edge2mean','m2']


def observation(tag,data,catalog):
    a,ys=d.sample(tag,True)
    return assemble(a,ys,d.w.LIMITS[tag],data,catalog)


def assemble(a,ys,limits,data,catalog):
    row=data['row']
    x,v=q.sphere(a)
    y,edges,cost=q.geometry(x[row])
    mean,r=q.means(v[row])
    ra,dec=q.coordinates(y)
    t=pd.DataFrame(dict(ra=ra,dec=dec,avg=mean,R=r))
    t['block']=d.vd.cells(t)
    t['local']=(a.block.values[row]==t.block.values[:,None]).all(axis=1)
    t['N'],t['m']=data['env'].T
    t['strict']=data['strict']
    for key,k in q.marks(v[row],cost).items():
        t[key]=k
    for j,e in enumerate(np.sort(edges,axis=1).T):
        t['edge'+str(j)]=e
    t['gap']=np.sort(cost,axis=1)[:,1]-cost.min(axis=1)
    t['center']=(mean-mean.mean())/10000.
    t['mean_weight']=a.weight.values[row].mean(axis=1)
    t['ntile']=(a.tile.values[row]%10).mean(axis=1)
    t['north']=(a.tile.values[row]>=10).mean(axis=1)
    t['assignment']=(a.kind.values[row]>=20).mean(axis=1)
    t['v2']=t.center**2
    t['R2']=r**2
    t['edge2mean']=edges.mean(axis=1)**2
    t['m2']=t.m.astype(float)**2
    t['density']=q.weight(t.m)
    dist,which=cKDTree(catalog.xy).query(y,workers=4)
    t['distance']=2.*np.arcsin(dist*.5)/ARCMIN
    t['act']=(t.distance<3.).astype(float)
    t['which']=np.where(t.act>0,which,-1)
    for k,z in zip(DEPEND,data['phot'].reshape(len(t),-1).T):
        t[k]=z
    t['clip']=np.clip(t[Y],-5.,5.)
    t['central']=ys[row].mean(axis=1)
    t['cib_change']=t['cib4_4.5']-t[Y]
    t['triple_change']=t['triple_4.5']-t[Y]
    lo,hi=q.C*np.log1p(limits)
    if (not np.isfinite(t.to_numpy(dtype=float)).all() or
        (edges<q.INNER).any() or (edges>=q.OUTER).any() or
        (r<=0.).any() or (r>=q.RMAX).any() or (mean<lo+q.RMAX).any() or
        (mean>hi-q.RMAX).any() or not np.all(t.density>0)):
        raise ValueError('quartet integrity')
    return t,row


def subset(t,variant):
    ok=np.ones(len(t),bool)
    h=t.H.to_numpy()
    return dict(main=ok,equal=ok,isolated=t.m.values==4,rich=t.m.values>4,wide=t.edge0.values>=2.5,
                strict=t.strict.values,outside=t.distance.values>20.,singlecell=ok,
                r1=t.R.values<1000.,r2=(t.R.values>=1000.)&(t.R.values<1500.),r3=t.R.values>=1500.,
                local=t.local.values,away=t.act.values==0,within=t.act.values>0,
                thirdH1=h<-.1,thirdH2=(h>=-.1)&(h<.1),thirdH3=h>=.1)[variant]


def metadata(t,row,weight):
    n=len(t)
    m=weight.sum()
    use=row.ravel()
    count=np.bincount(use)
    share=np.bincount(use,weights=np.repeat(weight,4))/(4.*m)
    avg=lambda v:(weight@v)/m
    return dict(eligible=n,distinct=np.sum(count>0),repeats=count.max(),
        peak_member=share.max(),eff_member=1./(share@share),mass=m,eff=m**2/(weight@weight),
        isolated=avg(t.m==4.),mean_m=avg(t.m),max_m=t.m.max(),mean_N=avg(t.N),
        mean_r=avg(t.R),mean_z=avg(np.expm1(t.avg/q.C)),mean_y=avg(t[Y]),
        fraction=avg(t.act),matched=int(t.act.sum()),clusters=t.loc[t.act>0,'which'].nunique(),
        interior=avg(t.local),tied=int(t.tied.sum()),tied_speed=int(t.tied_speed.sum()),
        expected_sd=np.sqrt(avg(t['var'])),indep_se=np.sqrt((weight**2)@t['var'])/m,
        obs_sd=np.sqrt(avg((t.A-avg(t.A))**2)))


def location(block,weight,x,names):
    b,i=np.unique(block,return_inverse=True)
    sx=np.zeros((len(b),len(names)))
    np.add.at(sx,i,x*weight[:,None])
    mass=np.bincount(i,weights=weight)
    total=mass.sum()
    mu=sx.sum(axis=0)/total
    score=(sx-mass[:,None]*mu)/total
    deleted=(sx.sum(axis=0)-sx)/(total-mass[:,None])
    flag=mass>0
    return cm.Estimate(b,flag,flag,names,mu,score,deleted),sx,mass


def group(t,variant):
    k=t.block.values
    if variant=='singlecell':
        return k[:,None]
    return np.c_[k,np.searchsorted([5,6,7,8,10],t.m.values,side='right'),
       np.searchsorted([1000.,1500.],t.R.values,side='right'),t.edge5.values>=6.]


class Sparse(ValueError):
    pass


@dataclass
class Moments:
    blocks:np.ndarray
    mass:np.ndarray
    gram:np.ndarray
    controls:list
    features:list
    outputs:list
    meta:dict

    def solve(self,mark,adjust=True):
        p=len(self.controls)
        ids=list(range(p)) if adjust else []
        ids+=[p+self.features.index(mark)]
        g=self.gram[:,ids][:,:,ids]
        c=self.gram[:,ids,p+len(self.features):]
        return slopes(self.blocks,g,c,self.outputs)


def moments(strata,w,u,x,y,controls,features,outputs):
    if (len(strata)!=len(w) or not np.all(w>0.) or len(w)<2 or
        (u.shape[1],x.shape[1],y.shape[1])!=(len(controls),len(features),len(outputs))):
        raise ValueError('inputs')
    order=np.lexsort(strata[:,::-1].T)
    s=strata[order]
    w=w[order]
    z=np.column_stack([u,x,y])[order]
    if not np.isfinite(z).all():
        raise ValueError('incomplete matrix')
    idx=np.r_[0,1+np.flatnonzero(np.any(np.diff(s,axis=0),axis=1)),len(w)]
    mass=np.add.reduceat(w,idx[:-1])
    avg=np.add.reduceat(z*w[:,None],idx[:-1],axis=0)/mass[:,None]
    centered=z-np.repeat(avg,np.diff(idx),axis=0)
    centered*=np.sqrt(w)[:,None]
    keep=np.repeat(np.diff(idx)>1,np.diff(idx))
    h=centered[keep]
    if len(h)<len(controls)+3:
        raise Sparse('insufficient matched positions')
    b,start=np.unique(s[keep,0],return_index=True)
    if len(b)<6:
        raise Sparse('insufficient area')
    g=np.array([d.T@d for d in np.split(h,start[1:])])
    p=len(controls)
    take=identify(g[:,:p,:p].sum(axis=0))
    sel=take+list(range(p,g.shape[2]))
    weights=np.add.reduceat(w[keep],start)
    names=[controls[j] for j in take]
    meta=dict(groups=len(mass),multiple=keep.sum(),usable_mass=weights.sum(),regions=len(b),
              columns=len(take),dropped=' '.join(k for k in controls if k not in names))
    return Moments(b,weights,g[:,sel][:,:,sel],names,features,outputs,meta)


def slopes(b,g,c,names):
    """Regress several outcomes together. The last regressor is the mark."""
    scale=np.sqrt(np.diag(g.sum(axis=0)))
    if (scale<1.e-10).any():
        raise Sparse('zero spread')
    g=g/scale[None,:,None]/scale[None,None,:]
    c=c/scale[None,:,None]
    G,C=g.sum(axis=0),c.sum(axis=0)
    loo=G-g
    ridge=np.linalg.eigvalsh(loo)[:,0].min()
    if ridge<=1.e-10:
        raise Sparse('singular deletion')
    coeff=np.linalg.solve(G,C)
    step=np.linalg.inv(G)[-1]/scale[-1]
    beta=coeff[-1]/scale[-1]
    score=step@(c-g@coeff)
    deleted=np.linalg.solve(loo,C-c)[:,-1]/scale[-1]
    # Cross-product of mark and outcome residuals after both nuisance projections.
    v=step/step[-1]
    terms=np.zeros_like(coeff)
    if len(v)>1:
        terms[:-1]=np.linalg.solve(G[:-1,:-1],C[:-1])
    null=v@(c-g@terms)
    leverage=(v@g@v)/(v@G@v)
    ss=scale[-1]**2*(v@G@v)
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=1.e-8)
    np.testing.assert_allclose(null.sum(axis=0)*scale[-1],beta*ss,atol=1.e-7)
    np.testing.assert_allclose(leverage.sum(),1.,atol=1.e-8)
    use=np.ones(len(b),bool)
    detail=dict(condition=np.linalg.cond(G),min_eigenvalue=ridge,ss=ss,peak=leverage.max(),
                eff_blocks=1./(leverage@leverage))
    return cm.Estimate(b,use,use,names,beta,score,deleted),null,leverage,detail
