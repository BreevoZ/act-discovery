"""Z30a. Optical conditioning and ACT microwave and catalog profiles on synthetic centers."""
from concurrent.futures import ThreadPoolExecutor
from copy import copy
from time import monotonic
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from . import random_centers as rc,moving_mask as k
from .compact import signature
from .shell_data import stack
from .pair_reference import cached

s,cell,c,r,d,al=k.s,k.cell,k.c,k.r,k.d,k.al
BASE=rc.FOLDER/'matrices'
CASES=['joint','core0','empty3','mask5','weighted','shared','donor_free']
FIELDS=k.FIELDS
FILTERS=list(al.FILTERS)
BATCH=6
BOUNDARY=np.array([.4,.55,.7,.85,1.1])
COUNT=np.array([3,5,8,12,20,40,np.inf])


def grids(parent,chi):
    # The 16-radius grid cell size is a conservative bound for the two smaller cylinders.
    wide=c.Grid(parent,chi,al.RADII[-1],c.L)
    values=[copy(wide) for _ in al.RADII]
    for g,radius in zip(values,al.RADII):
        g.radius=radius
    return values


def geometry(tab,grid):
    first=grid[0].evaluate(tab,3.,workers=1,same=False)
    take,_=c.subset(tab,first,minimum=1)
    order=np.flatnonzero(take)
    a=tab.iloc[order]
    if not len(a):
        return order,np.empty((0,3,9))
    t=np.stack([first[take]]+[g.evaluate(a,3.,workers=1,same=False) for g in grid[1:]],axis=1)
    if ((np.diff(t[:,:,0],axis=1)<0).any() or (np.diff(t[:,:,6],axis=1)!=0.).any()
           or (t[:,:,3:5]<=0.).any()):
        raise ArithmeticError('nested random lists')
    return order,t


def projected(tab,t,x,model):
    if model=='weighted':
        weight=tab.weight.values
        root=np.sqrt(weight)
        net=np.empty((len(tab),3))
        rank=np.zeros(3,int)
        for j in range(3):
            basis=r.basis(tab,t[:,j],x[:,j],True)
            y,rank[j]=r.remove(root[:,None]*basis,root*x[:,j,0])
            net[:,j]=y*root
        power=(net**2/weight[:,None]).sum(axis=0)
    else:
        weight=np.ones(len(tab))
        net,rank=r.residuals(tab,t,x,'shared' if model=='shared' else 'joint')
        power=(net**2).sum(axis=0)
    np.testing.assert_allclose((net*x[:,:,0]).sum(axis=0),power,rtol=1.e-8,atol=5.e-7)
    np.testing.assert_allclose(net.sum(axis=0),0.,atol=2.e-7)
    np.testing.assert_allclose((net*t[:,:,0]).sum(axis=0),0.,atol=3.e-6)
    return net,weight,power,rank


def blank(block,n):
    g=len(CASES)
    return dict(block=block,initial=n,neighbors=0,eligible=np.zeros(g,int),size=np.zeros(g,int),
       norm=np.zeros(g),norm2=np.zeros(g),rank=np.zeros((g,3),int),power=np.zeros((g,3)),
       donor=np.zeros((g,2),int),core=np.zeros((g,2),int),
       redshift=np.zeros((g,4),int),hist=np.zeros((g,3,len(COUNT)-1),int),
       means=np.zeros((g,6)),total=np.zeros((g,3,5,len(FIELDS))),
       matrix=np.zeros((g,2,len(FIELDS),3,3)),audit=np.zeros(4))


def sample_labels(tab,t,tree,band,off):
    near=tree.query(c.points(tab.ra.values,tab.dec.values),workers=1)[0]<2.*np.sin(1.5*c.ARCMIN)
    core=t[:,0,6]>0.
    if (core&~near).any() or (tab.donor_core.values&~core).any():
        raise ArithmeticError('unmatched real core')
    use=s.fraction(band)>=.8
    outside=s.fraction(off)>=.8
    if (outside&~use).any():
        raise ArithmeticError('mask membership')
    sets=dict(joint=use,core0=use&~core,empty3=use&~near,mask5=outside,weighted=use,shared=use,
           donor_free=use&~tab.donor_near.values)
    return sets,near,core


def populate(ans,tab,t,x,labels,band,off,sets,near,core):
    for j,key in enumerate(CASES):
        take=sets[key]
        n=take.sum()
        ans['eligible'][j]=n
        if n<c.MIN:
            continue
        # Donor-free samples often repeat the main one exactly.
        if key=='donor_free' and np.array_equal(take,sets['joint']):
            for name in ['size','norm','norm2','rank','power','donor','core','redshift','hist',
                         'means','total','matrix']:
                ans[name][j]=ans[name][0]
            continue
        a=tab.iloc[take]
        y=t[take]
        v=x[take]
        net,w,power,rank=projected(a,y,v,key)
        used=off[take] if key=='mask5' else band[take]
        obs=np.concatenate([used[...,3:8]/used[...,1:2],used[...,1:2]/used[...,0:1],
                            labels[take]],axis=3)
        sky=k.filters(obs)
        ans['size'][j]=n
        ans['norm'][j]=w.sum()
        ans['norm2'][j]=w@w
        ans['rank'][j]=rank
        ans['power'][j]=power
        ans['donor'][j]=[a.donor_near.sum(),a.donor_core.sum()]
        ans['core'][j]=[core[take].sum(),near[take].sum()]
        ans['redshift'][j]=np.histogram(a.z,BOUNDARY)[0]
        ans['hist'][j]=np.stack([np.histogram(y[:,m,0],COUNT)[0] for m in range(3)])
        ans['means'][j]=w@np.column_stack([a.z.values,y[:,:,0],y[:,0,6],a.weight.values])
        ans['total'][j]=np.einsum('n,nkbf->kbf',w,obs)
        ans['matrix'][j]=(net.T@sky.reshape(n,-1)).reshape(3,2,len(FIELDS),3).transpose(1,2,0,3)
    return ans


def region(inputs,xy,cat,tree,grid,real,tab,by,block,audit):
    ids=by.get(block,[])
    ans=blank(block,len(ids))
    if not len(ids):
        return ans
    order,t=geometry(tab.iloc[ids],grid)
    ans['neighbors']=len(order)
    if not len(order):
        return ans
    a=tab.iloc[ids[order]]
    x=c.evaluate(t.reshape(-1,9)).reshape(len(t),3,3)
    patch=cell.prepare(inputs,a.ra.values,a.dec.values,a.chi.values,xy)
    circles=patch.measure()
    band=cell.rings(circles)
    off=k.outside(band)
    sets,near,core=sample_labels(a,t,real,band,off)
    labels=r.catalog(a,tree,cat.z)
    if audit:
        j=int(t[:,2,0].argmax())
        row=a.iloc[[j]]
        coord=c.coords(row)[0]
        ref=np.stack([c.brute(coord,h.points,h.radius,c.L,3.,same=False) for h in grid])
        np.testing.assert_allclose(t[j],ref,rtol=1.e-10,atol=2.e-9)
        np.testing.assert_array_equal(r.direct(row,cat.xy,cat.z),labels[j])
        truth=patch.brute(j)
        np.testing.assert_allclose(truth,circles[j],rtol=5.e-10,atol=2.e-14)
        ans['audit'][:]=[1.,abs(t[j]-ref).max(),abs(truth-circles[j]).max(),float(a.id.iloc[j]<0)]
    return populate(ans,a,t,x,labels,band,off,sets,near,core)


def validate(z,block):
    np.testing.assert_array_equal(z['block'],block)
    for j,k in enumerate(CASES):
        n=z['size'][:,j]
        np.testing.assert_array_equal(n,np.where(z['eligible'][:,j]>=c.MIN,z['eligible'][:,j],0))
        np.testing.assert_array_equal(n,z['redshift'][:,j].sum(axis=1))
        np.testing.assert_array_equal(np.broadcast_to(n[:,None],(len(n),3)),z['hist'][:,j].sum(axis=2))
        if k!='weighted':
            np.testing.assert_array_equal(n,z['norm'][:,j])
        if k in ['shared','weighted']:
            np.testing.assert_array_equal(n,z['size'][:,0])
        if k in ['core0','empty3'] and z['core'][:,j,0].sum():
            raise ValueError('nonempty radial core')
        if k=='empty3' and z['core'][:,j,1].sum():
            raise ValueError('nonempty projected core')
        if k=='donor_free' and z['donor'][:,j,0].sum():
            raise ValueError('included donor')
    if (not all(np.isfinite(v).all() for v in z.values()) or
          (z['eligible']>z['neighbors'][:,None]).any() or (z['neighbors']>z['initial']).any()):
        raise ArithmeticError('random selection')


def version(part,block,cat):
    masks=rc.pr.BASE/'random_center.npz' if part=='pilot' else rc.FOLDER/'complement_mask.npz'
    if part not in rc.PARTS or not masks.is_file():
        raise ValueError('run the random center audit first')
    return signature(*[Path(v.__file__) for v in [rc,r,d,s,al,k,c.ss,d.pv,cell,s.so.ilc_cov]],
       Path(__file__),Path(cell.__file__).with_suffix('.cpp'),Path(c.ss.__file__).with_suffix('.cpp'),
       Path(cell.car_xy.__code__.co_filename),Path(s.so.ilc_cov.belt.__code__.co_filename),
       c.key('lrg'),s.so.ss.range_data.MANIFEST,rc.pr.version(),part,block,cat.xy,cat.z,
       masks,FIELDS,FILTERS,CASES,BATCH)


def collect(part,read_only=False):
    start=monotonic()
    parent=s.collect('lrg',read_only=True)
    active=parent['n'][:,0]>0
    block=parent['block'][active]
    cat=d.cp.Catalogs.read()
    stamp=version(part,block,cat)
    paths=[BASE/part/f'{j:04d}.npz' for j in range(0,len(block),BATCH)]
    if any(not path.exists() for path in paths):
        if read_only:
            raise ValueError('missing synthetic summaries')
        s.verify()
        cell.native()
        c.native()
        c.ss.native()
    prepared=None
    items=[]
    with s.so.ilc_cov.strips() as inputs,ThreadPoolExecutor(max_workers=3) as pool:
        for i,path in enumerate(paths):
            blocks=block[i*BATCH:(i+1)*BATCH]
            def build():
                nonlocal prepared
                if prepared is None:
                    tab,info=rc.selected(part,inputs[0],block)
                    by=tab.groupby('block').indices
                    src=c.sources('lrg')
                    grid=grids(src,tab.chi.min())
                    real=cKDTree(c.points(src.ra.values,src.dec.values))
                    prepared=cell.cluster_xy(inputs[0],cat.xy),cat,cKDTree(cat.xy),grid,real,tab,by
                    del src
                def job(k):
                    return region(inputs,*prepared,k,k==blocks[0])
                out=stack(list(pool.map(job,blocks)))
                validate(out,blocks)
                print(part,i*BATCH+len(blocks),len(block),round(monotonic()-start,1),flush=True)
                return out
            items.append(cached(path,signature(stamp,blocks),build))
    z={k:np.concatenate([m[k] for m in items]) for k in items[0]}
    validate(z,block)
    return z,{k:v[active] for k,v in parent.items()}


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('part',choices=rc.PARTS)
    z,_=collect(parser.parse_args().part)
    print(z['initial'].sum(),z['neighbors'].sum(),dict(zip(CASES,z['size'].sum(axis=0))))
