"""Z61. Paired galaxy and random aperture changes in the same ACT sky areas."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from . import radio_random_sums as z

g,rs,d,b=z.g,z.rs,z.d,z.b
SKY=['galaxy','random','residual']
OPERATIONS=z.CUTS+['D_change','A_change','joint_change','exchange']
FAMILY=[('random','D_change',0),('random','A_change',0),('random','joint_change',0),
        ('residual','D_change',0),('residual','A_change',0),('random','exchange',1)]


@dataclass
class Matched:
    cell: np.ndarray
    mass: np.ndarray
    sums: np.ndarray
    info: dict


def combine(keys,x):
    code,_,values=rs.counts(keys,x)
    return code,values


def galaxy(q,group,y):
    """Aggregate original real-galaxy numerators to cell and depth."""
    full=group['all']
    code=2*rs.sky_blocks(q.ra.values,q.dec.values)+q.deep.values
    level=np.unique(code[full.row])
    mass=None
    out=[]
    for key in z.CUTS:
        h=group[key]
        j=np.searchsorted(level,code[h.row])
        np.testing.assert_equal(level[j],code[h.row])
        matrix=csr_matrix((h.weight,(2*j+h.arm,h.row)),shape=(2*len(level),len(q)))
        pop=(matrix@np.ones(len(q))).reshape(-1,2)
        if mass is None:
            mass=pop[:,0]
        np.testing.assert_allclose(pop[:,0],mass,rtol=1.e-10)
        np.testing.assert_allclose(pop[:,1],mass,rtol=1.e-10)
        product=(matrix@y.reshape(len(q),-1)).reshape(len(level),2,4,2)
        out.append(product.mean(axis=1))
    if (mass<=0.).any():
        raise ArithmeticError('zero galaxy weight')
    return level,mass,np.stack(out,axis=1)


def aligned(real,random,depth=True):
    """Normalize each random group separately for each cut. Preserve real mass."""
    level,mass,gal=real
    key,ref=random
    if not depth:
        _,gal=combine(level//2,gal)
        level,mass=combine(level//2,mass)
        key,ref=combine(key//2,ref)
        level=level*2
        key=key*2
    common,ia,ib=np.intersect1d(level,key,return_indices=True)
    den=ref[ib,:,0]
    use=(den>0.).all(axis=1)
    ia,ib=ia[use],ib[use]
    if not len(ia):
        raise ValueError('empty joint support')
    w=mass[ia]
    expected=w[:,None,None]*ref[ib,:,1:]/ref[ib,:,0:1]
    pair=np.stack([gal[ia],expected.reshape(len(ia),4,4,2)],axis=1)
    info=dict(groups=len(ia),lost=len(level)-len(ia),fraction=w.sum()/mass.sum(),
              original=mass.sum(),min_joint=ref[ib,3,0].min(),
              **{'ref_'+label:ref[ib,j,0].sum() for j,label in enumerate(z.CUTS)})
    loc=common[use]//2
    cells,weights=combine(loc,w)
    _,num=combine(loc,pair)
    return Matched(cells,weights,num,info)


def reference(rnd,j,weight=0,half=None):
    k,t=rnd
    keep=np.ones(len(k),bool) if half is None else k%2==half
    return combine(k[keep]//2,t[keep,j,weight])


def convert(frame):
    v=frame.sums
    # cell, sample, cut, map, disk/annulus
    v=np.concatenate([v,v[:,:1]-v[:,1:]],axis=1)
    v=np.concatenate([v,v[:,:,1:]-v[:,:,:1],v[:,:,1:2]-v[:,:,2:3]],axis=2)
    v=np.concatenate([v,v[:,:,:,2:3]-v[:,:,:,:1]],axis=3)
    return np.concatenate([v[...,:1]-v[...,1:],v],axis=-1)


def profile(frame,case,radius):
    values=convert(frame)
    avg,err,loo=rs.summarize(frame.mass,values)
    rows=[]
    for i,sky in enumerate(SKY):
        for j,selection in enumerate(OPERATIONS):
            for k,name in enumerate(g.NAMES):
                for l,term in enumerate(g.FIELDS):
                    idx=i,j,k,l
                    x=loo[(slice(None),)+idx]
                    rows.append(dict(test=case,radius=radius,sample=sky,stage=selection,
                            map=name,field=term,value=avg[idx],se=err[idx],
                            low=x.min(),high=x.max()))
    return rows


def block_rows(frame):
    rows=[]
    for i,c in enumerate(frame.cell):
        for j,k in enumerate(z.CUTS):
            for l,name in enumerate(d.MAPS):
                x=frame.sums[i,:,j,l]
                rows.append(dict(cell=c,mass=frame.mass[i],stage=k,map=name,
                       galaxy_disk=x[0,0],galaxy_annulus=x[0,1],
                       random_disk=x[1,0],random_annulus=x[1,1]))
    return rows


def targets(frame):
    v=convert(frame)
    return np.column_stack([v[:,SKY.index(sky),OPERATIONS.index(k),j,0] for sky,k,j in FAMILY])

def inference(frame,width=6,offset=0):
    cell=g.r.region(frame.cell,width,offset)
    _,t=combine(cell,np.column_stack([frame.mass,targets(frame)]))
    mass,y=t[:,0],t[:,1:]
    mean,se,loo=rs.summarize(mass,y)
    draws=rs.bootstrap(mass,y,n=g.m.REPS)
    pct=np.percentile(draws,[.5,2.5,97.5,99.5],axis=0)
    p=rs.sign(y/np.maximum(1.e-12,np.linalg.norm(y,axis=0)),n=g.m.SIGNS)
    adjusted=rs.holm(p)
    out=[]
    for k,(sky,stage,j) in enumerate(FAMILY):
        out.append(dict(width=width,offset=offset,sample=sky,stage=stage,map=d.MAPS[j],
              blocks=len(mass),mass=mass.sum(),largest=mass.max()/mass.sum(),value=mean[k],se=se[k],
              lo_delete=loo[:,k].min(),hi_delete=loo[:,k].max(),reps=g.m.REPS,
              lo99=pct[0,k],lo95=pct[1,k],hi95=pct[2,k],hi99=pct[3,k],
              signs=g.m.SIGNS,p=p[k],holm=adjusted[k]))
    return out


def variants(j):
    yield 'main',dict(j=j)
    yield 'weight',dict(j=j,weight=1)
    yield 'sky',dict(j=j)
    for k in [0,1]:
        yield 'half'+str(k),dict(j=j,half=k)
    if j==d.MAIN:
        yield 'west',dict(j=3)
        yield 'east',dict(j=4)


def check(base,t,frame):
    """On shared support check a separate aggregation by sky cell only."""
    if frame.info['lost']==0:
        np.testing.assert_equal(base.cells,frame.cell)
        np.testing.assert_allclose(base.mass,frame.mass,rtol=1.e-10)
        for k,key in enumerate(z.CUTS):
            x=t[key][:,:,:4,1:].mean(axis=1)
            np.testing.assert_allclose(x,frame.sums[:,0,k],atol=1.e-7,rtol=1.e-10)


def run():
    q,s,y,flags=g.inputs()
    rnd=z.combined()
    h=g.m.design(q,s)
    profiles=[]
    support=[]
    coarse=[]
    for j,radius in enumerate(d.RADII):
        val=g.maps(y,j)
        group,t=g.compare(h,val,*z.p.flags(flags,j))
        real=galaxy(q,group,val)
        for name,opts in variants(j):
            frame=aligned(real,reference(rnd,**opts),depth=name!='sky')
            check(group['all'],t,frame)
            support.append(dict(radius=radius,test=name,cells=len(frame.cell),mass=frame.mass.sum(),**frame.info))
            profiles.extend(profile(frame,name,radius))
            if j==d.MAIN and name=='main':
                test=inference(frame)
                print(pd.DataFrame(test).to_string(index=False),flush=True)
                blocks=block_rows(frame)
                for w,k in [(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]:
                    coarse.extend(inference(frame,w,k))
        del group,t,val
    for label,rows in [('support',support),('profile',profiles),('test',test),
                        ('blocks',blocks),('coarse',coarse)]:
        b.write(label,rows)


if __name__=='__main__':
    run()
