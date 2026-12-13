"""Z27d. Integrate catalog occupancy around exact spherical circles of fixed offset."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
from scipy.spatial import cKDTree
from . import cylinder_bands as b,square_offset as so
from .compact import signature
from .pair_reference import cached
from .shell_data import stack

c,d,cx,m=b.c,b.d,b.cx,b.m
BASE=c.BASE/'bearing'
TAU=3.*c.ARCMIN
SHIFTS=so.eo.AMOUNTS[:5]
MASKS=['usual','strict','five']
FIELDS=['any','linked','unlinked','count','best','other','inner','middle','outer','beyond']


def union(num,i,phase,prob):
    """Fraction covered by a union of intervals on each of num circles, in turns."""
    if (len(i)!=len(phase) or len(i)!=len(prob) or num<1 or (i<0).any() or (i>=num).any()
        or (prob<0.).any() or (prob>1.).any() or not np.isfinite(prob+phase).all()):
        raise ValueError('arc')
    mult=np.bincount(i,minlength=num)
    mass=np.bincount(i,weights=prob,minlength=num).astype(float)
    dup=mult[i]>1
    if dup.any():
        labels,inv=np.unique(i[dup],return_inverse=True)
        inv=inv.ravel()
        r=prob[dup]
        lo=(phase[dup]-.5*r)%1.
        hi=lo+r
        wrap=hi>1.
        a=np.r_[inv,inv[wrap]]
        x=np.r_[lo,np.zeros(wrap.sum())]
        y=np.r_[np.minimum(1.,hi),hi[wrap]-1.]
        order=np.lexsort((x,a))
        x=x[order]
        y=y[order]
        a=a[order]
        # Integer offsets make the running maximum restart automatically at a new circle.
        previous=np.r_[-1.,np.maximum.accumulate(y+a)[:-1]]-a
        exposed=np.maximum(0.,y-np.maximum(x,previous))
        mass[labels]=np.bincount(a,weights=exposed,minlength=len(labels))
    if (mass>1.+5.e-10).any() or (mass<0.).any():
        raise ArithmeticError('circular occupancy')
    return np.minimum(1.,mass)


def fraction(beta,delta):
    """Fraction of bearings intersecting a disk of angular radius TAU."""
    den=np.sin(beta)*np.sin(delta)
    numer=np.sin(TAU/2.)**2-np.sin((beta-delta)/2.)**2
    arg=np.divide(numer,den,out=np.asarray(numer>0.,float),where=den>1.e-22)
    return 2./np.pi*np.arcsin(np.sqrt(np.clip(arg,0.,1.)))


def candidates(tab,tree,z):
    center=c.points(tab.ra.values,tab.dec.values)
    limit=2.*np.sin((SHIFTS.max()*c.ARCMIN+TAU)*.5)
    pairs=cKDTree(center).sparse_distance_matrix(tree,limit,output_type='ndarray')
    i,j=pairs['i'],pairs['j']
    ra=np.deg2rad(tab.ra.values)
    east=np.column_stack([-np.sin(ra),np.cos(ra),np.zeros(len(ra))])
    north=np.cross(center,east)
    ref=tree.data[j]
    phase=np.arctan2((ref*north[i]).sum(axis=1),(ref*east[i]).sum(axis=1))/(2.*np.pi)
    beta=2.*np.arcsin(pairs['v']*.5)
    u=b.area_variable(pairs['v'],tab.chi.values[i])
    red=tab.z.values[i]
    link=abs(red-z[j])<.03*(1.+red)
    ring=np.searchsorted([.2,.8,1.],u,side='right')
    return i,j,beta,phase,link,ring


def count_fields(out,i,link,ring,weight):
    np.add.at(out[:,3],i,weight)
    np.add.at(out[:,4],i[link],weight[link])
    np.add.at(out[:,5],i[~link],weight[~link])
    np.add.at(out[:,6:],(i[link],ring[link]),weight[link])


def pair(tab,source,tree,shift,validate=False):
    """Observed pair and mean over a common rigid rotation in each local tangent plane."""
    n=len(tab)
    i,j,beta,phase,link,ring=source
    delta=2.*np.arcsin(np.cos(np.deg2rad(tab.dec.values))*np.sin(.5*shift*c.ARCMIN))
    if delta.min()<=2.*TAU:
        raise ValueError('a shifted disk may overlap the core')
    keep=abs(beta-delta[i])<=TAU+1.e-14
    i,j,beta,phase,link,ring=(x[keep] for x in source)
    result=np.zeros((n,2,len(FIELDS)))
    actual,spin=result[:,0],result[:,1]
    prob=fraction(beta,delta[i])
    spin[:,0]=union(n,i,phase,prob)
    spin[:,1]=union(n,i[link],phase[link],prob[link])
    count_fields(spin,i,link,ring,prob)
    for sign in (-1.,1.):
        pos=c.points((tab.ra.values+sign*shift/60.)%360.,tab.dec.values)
        ok=((pos[i]-tree.data[j])**2).sum(axis=1)<(2.*np.sin(.5*TAU))**2
        hits=np.bincount(i[ok],minlength=n)>0
        links=np.bincount(i[ok&link],minlength=n)>0
        if validate:
            independent=tree.query(pos)[0]<2.*np.sin(.5*TAU)
            np.testing.assert_array_equal(hits,independent)
        actual[:,0]+=.5*hits
        actual[:,1]+=.5*links
        count_fields(actual,i[ok],link[ok],ring[ok],np.full(ok.sum(),.5))
    result[:,:,2]=result[:,:,0]-result[:,:,1]
    np.testing.assert_allclose(result[:,:,3],result[:,:,4:6].sum(axis=2),atol=1.e-10)
    np.testing.assert_allclose(result[:,:,4],result[:,:,6:].sum(axis=2),atol=1.e-10)
    if (result.min()< -1.e-10 or (result[:,:,0]>result[:,:,3]+1.e-10).any()
        or not np.isfinite(result).all()):
        raise ArithmeticError('mean incidence')
    return result


def region(tab,t,x,valid,strict,tree,z):
    source=candidates(tab,tree,z)
    plate=np.stack([pair(tab,source,tree,shift,validate=True) for shift in SHIFTS],axis=1)
    size=np.zeros((len(MASKS),2),int)
    power=np.zeros((len(MASKS),len(b.CASES),4))
    score=np.zeros(power.shape+(2,len(FIELDS)))
    means=np.zeros((len(MASKS),2,len(FIELDS)))
    for h,key in enumerate(MASKS):
        flags=strict if key=='strict' else valid
        use,both=so.eo.select(flags,'five' if key=='five' else 'near')
        if use.sum()<c.MIN:
            continue
        w=both[use]/both[use].sum(axis=1)[:,None]
        y=np.einsum('ij,ijkl->ikl',w,plate[use])
        size[h]=use.sum(),both[use].sum()
        means[h]=y.sum(axis=0)
        for k,model in enumerate(b.CASES):
            net,power[h,k],rank=m.projection(tab.iloc[use],t[use],x[use],model)
            score[h,k]=(net.T@y.reshape(len(net),-1)).reshape(4,2,-1)
    return dict(size=size,power=power,score=score,means=means,block=tab.block.iloc[0])


def collect(tag):
    start=monotonic()
    full,idx,tab,t,block=d.populations(tag)
    cat=d.cp.Catalogs.read()
    foot,mask=so.sky.load(tag,full)
    valid=(foot[idx]>0)&(mask[idx]>0)
    strict=valid&(mask[idx]==2)
    np.testing.assert_equal(strict[:,0],tab.strict.to_numpy())
    np.testing.assert_equal(so.sky.RA[1:11:2],-SHIFTS)
    np.testing.assert_equal(so.sky.RA[2:11:2],SHIFTS)
    if not valid[:,0].all():
        raise ArithmeticError('center')
    x=c.evaluate(t)
    stamp=signature(*[Path(v.__file__) for v in (b,d,d.pv,m,cx,so.eo,so.sky)],
             Path(__file__),cat.xy,cat.z,t,x,valid,strict,idx,tab.ra.values,tab.dec.values,
             tab.kind.values,tab.chi.values,tab.z.values,block,c.key(tag),SHIFTS,MASKS,FIELDS)
    by=tab.groupby('block').indices
    tree=cKDTree(cat.xy)
    parts=[]
    with ThreadPoolExecutor(max_workers=3) as pool:
        for first in range(0,len(block),c.BATCH):
            ids=block[first:first+c.BATCH]
            def build():
                def job(cell):
                    ix=by[cell]
                    return region(tab.iloc[ix],t[ix],x[ix],valid[ix],strict[ix],tree,cat.z)
                data=stack(list(pool.map(job,ids)))
                print(tag,first+len(ids),len(block),round(monotonic()-start,1),flush=True)
                return data
            parts.append(cached(BASE/tag/f'{first:04d}.npz',signature(stamp,ids),build))
    out={k:np.concatenate([p[k] for p in parts]) for k in parts[0]}
    np.testing.assert_array_equal(out['block'],block)
    if ((out['size'][:,1:,0]>out['size'][:,:1,0]).any()
          or not all(np.isfinite(v).all() for v in out.values())):
        raise ArithmeticError('selection')
    return out


if __name__=='__main__':
    for sample in cx.TAGS:
        collect(sample)
