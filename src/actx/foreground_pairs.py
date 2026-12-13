"""Z5c. Disjoint foreground pairs and stacked counts in the BOSS–DESI overlap."""
from time import monotonic
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.io import fits
from . import conditional_data as cd, velocity_data as vd, selection_rings as sr
from .geometry import ARCMIN
from .robustness import xyz
from .compact import signature,write_npz,write_csv

ROOT=vd.FOLDER/'compact'/'foreground'
COLS=['z','mi','ri','iz','fi','size']
SCALE=np.array([.04,.3,.15,.15,.4,.6])
CHECK=COLS+['ext','psf','dust']
EDGES=np.array([0.,.2,.4,.6,.8,1.,1.25,1.5,1.75,2.,2.5,3.,4.,5.,7.,10.,12.,15.,24.,30.,36.])
SAMPLES=['random','high','weight','low']
RADII={'main':1.25,'tight':.85,'loose':1.75}
CAPS=['ngc','sgc']


def vectors(d):
    return xyz(d.ra.values,d.dec.values)


def catalog(cap):
    with fits.open(cd.raw('cmass_'+cap),memmap=True) as h:
        x=h[1].data
        w,_,_=cd.weights('cmass',x)
        z=x['Z'].astype(float)
        model=x['MODELFLUX'][:,2:5].astype(float)
        ext=x['EXTINCTION'][:,2:5].astype(float)
        fiber=x['FIBER2FLUX'][:,3].astype(float)
        size=x['R_DEV'][:,3].astype(float)
        ok=(w>0)&(z>.43)&(z<.70)&(size>0)&(model.min(axis=1)>0)&(fiber>0)
        red,i,infra=(-2.5*np.log10(model[ok])-ext[ok]).T
        f=-2.5*np.log10(fiber[ok])-ext[ok,1]
        a=pd.DataFrame(dict(ra=x['RA'][ok].astype(float),dec=x['DEC'][ok].astype(float),
             z=z[ok],mi=i,ri=red-i,iz=i-infra,fi=f,size=np.log(size[ok]),ext=ext[ok,1],
             psf=x['PSF_FWHM'][ok,3].astype(float),dust=x['EB_MINUS_V'][ok].astype(float),
             id=np.flatnonzero(ok)))
    a['block']=cd.cells(a)
    if not np.isfinite(a.values).all():
        raise ValueError('nonfinite foreground')
    return a


def coverage(a,cap,rng):
    with fits.open(cd.raw('lrg_'+cap+'_random'),memmap=True) as f:
        d=f[1].data
        train=rng.random(len(d))<.5
        ra=d['RA'].astype(float)
        dec=d['DEC'].astype(float)
        tile=d['NTILE'][train].astype(int)
        tree=cKDTree(xyz(ra[train],dec[train]))
        dist,idx=tree.query(vectors(a),k=6,workers=5)
        agree=(tile[idx]==tile[idx[:,0],None]).all(axis=1)
        use=agree&(dist[:,-1]<2*np.sin(2.5*ARCMIN))
        return np.where(use,tile[idx[:,0]],0),np.column_stack([ra[~train],dec[~train]])


def counterpart(a,lrg):
    tree=cKDTree(vectors(lrg))
    dist,k=tree.query(vectors(a),workers=5)
    sep=120*np.arcsin(.5*dist)/ARCMIN
    dz=np.abs(lrg.z.values[k]-a.z.values)
    seen=(sep<=1.)&(dz<.003*(1+a.z.values))
    absent=sep>3.
    if len(np.unique(k[seen]))!=seen.sum():
        # A single observed spectrum must not appear twice. Remove ambiguous BOSS duplicates.
        seen&=np.bincount(k[seen],minlength=len(lrg))[k]==1
    return np.where(seen,1,np.where(absent,0,-1)),(lrg.tile.values[k]%10)


def greedy(features,first,second,max_radius,k=6):
    if not len(first) or not len(second):
        return np.empty((0,2),int),np.empty(0)
    q=min(k,len(second))
    dist,j=cKDTree(features[second]).query(features[first],k=q)
    dist=dist.reshape(len(first),q)
    i,col=np.nonzero(dist<=max_radius)
    j=j.reshape(len(first),q)[i,col]
    sep=dist[i,col]
    taken=np.zeros(len(first),bool)
    used=np.zeros(len(second),bool)
    pairs=[]
    for g in np.argsort(sep,kind='stable'):
        if not taken[i[g]] and not used[j[g]]:
            pairs.append(g)
            taken[i[g]]=True
            used[j[g]]=True
    pairs=np.asarray(pairs,int)
    return np.column_stack([first[i[pairs]],second[j[pairs]]]),sep[pairs]


def pairing(a):
    x=a[COLS].values/SCALE
    state=a.seen.values
    pos=[];ds=[]
    for ix in a.groupby(['block','ntile'],sort=True).indices.values():
        selected,dist=greedy(x,ix[state[ix]==1],ix[state[ix]==0],max(RADII.values()))
        if len(selected):
            pos.append(selected);ds.append(dist)
    ids=np.concatenate(pos)
    dist=np.concatenate(ds)
    if len(np.unique(ids))!=ids.size:
        raise ValueError('reused foreground')
    np.testing.assert_array_equal(state[ids],np.broadcast_to([1,0],ids.shape))
    for col in ['block','ntile']:
        v=a[col].values[ids]
        np.testing.assert_array_equal(v[:,0],v[:,1])
    return ids,dist


def shell(x,y,w,idx):
    grid=sr.Counts(x,y,w,EDGES)
    return grid.count(idx.ra.values,idx.dec.values)


def reduce(a,ids,dist,cap,rnd):
    p=a.iloc[ids.ravel()]
    out=np.zeros((len(p),len(EDGES)-1,len(SAMPLES)))
    # The second half of randoms probes angular exposure, without a radial weight.
    out[:,:,0]=shell(*rnd.T,np.ones(len(rnd)),p)[:,:,1]
    t=cd.read('elg',cap)
    for key,ok in [('high',t.z>1.2),('low',t.z<1.)]:
        v=t.loc[ok]
        counts=shell(v.ra.values,v.dec.values,v.w.values,p)
        out[:,:,SAMPLES.index(key)]=counts[:,:,1]
        if key=='high':
            out[:,:,SAMPLES.index('weight')]=counts[:,:,0]
    values=out.reshape(len(ids),2,len(EDGES)-1,len(SAMPLES))
    result={}
    info=[]
    for lab,cut in RADII.items():
        use=dist<=cut
        active=ids[use]
        s=a.iloc[active[:,0]]
        keys=(10*s.block+s.ntile).to_numpy()
        unique,q=np.unique(keys,return_inverse=True)
        sums=np.zeros((len(unique),*values.shape[1:]))
        np.add.at(sums,q,values[use])
        result[lab+'_sums']=sums
        result[lab+'_block']=unique//10
        result[lab+'_tile']=unique%10
        result[lab+'_n']=np.bincount(q)
        for tag,mask in [('all',np.ones(len(active),bool)),('one',keys%10==1),('deep',keys%10>=3)]:
            if not mask.any():
                continue
            sub=active[mask]
            for field in CHECK:
                v=a[field].values[sub]
                pooled=np.sqrt(np.mean(np.var(v,axis=0,ddof=1)))
                info.append(dict(cap=cap,sample=lab,depth=tag,field=field,n=len(sub),
                    dist=np.mean(dist[use][mask]),seen=v[:,0].mean(),other=v[:,1].mean(),
                    sd=pooled,smd=(v[:,0]-v[:,1]).mean()/pooled))
    return result,pd.DataFrame(info)


def run():
    from .dipole_mass import pack,unpack
    start=monotonic()
    base=signature(Path(__file__),Path(sr.__file__),Path(sr.__file__).with_suffix('.cpp'),
                   Path(vd.__file__),Path(cd.__file__),Path('data/checksums.json'),EDGES)
    lrg=None
    tables=[];support=[]
    # Independent deterministic random streams per cap for restartability.
    seeds=np.random.SeedSequence(38165).spawn(len(CAPS))
    for j,cap in enumerate(CAPS):
        dest=ROOT/(cap+'.npz')
        key=signature(base,cap)
        if not dest.exists():
            if lrg is None:
                lrg=vd.catalog('lrg')
            a=catalog(cap)
            tile,rnd=coverage(a,cap,np.random.default_rng(seeds[j]))
            seen,actual=counterpart(a,lrg[lrg.north==(cap=='ngc')])
            selected=(tile>0)&(seen==1)
            agree=np.mean(np.minimum(tile[selected],4)==actual[selected])
            a=a.assign(ntile=tile,seen=seen)
            b=a[(a.ntile>0)&(a.seen>=0)].copy()
            ids,dist=pairing(b)
            meta=pd.DataFrame([dict(cap=cap,parent=len(a),in_footprint=int((tile>0).sum()),
                       counterparts=int(selected.sum()),nonmatches=int((b.seen==0).sum()),
                       ambiguous=int(((tile>0)&(seen<0)).sum()),tile_agreement=agree,
                       randoms=len(rnd),pairs=int((dist<=RADII['main']).sum()))])
            print(meta.to_string(index=False),flush=True)
            arrays,checks=reduce(b,ids,dist,cap,rnd)
            write_npz(dest,key=key,checks=pack(checks),support=pack(meta),**arrays)
            del rnd
        with np.load(dest,allow_pickle=False) as z:
            if str(z['key'])!=key:
                raise ValueError('stale foreground selection')
            for k in z.files:
                if z[k].dtype.hasobject:
                    raise ValueError('bad archive')
            tables.append(unpack(z['checks']))
            support.append(unpack(z['support']))
        print(cap,dest.stat().st_size,round(monotonic()-start,1),flush=True)
    write_csv(vd.OUT/'foreground_balance.csv',pd.concat(tables,ignore_index=True))
    write_csv(vd.OUT/'foreground_support.csv',pd.concat(support,ignore_index=True))


if __name__=='__main__':
    run()
