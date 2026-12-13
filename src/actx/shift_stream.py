"""Displacement falsification for the frozen Z1 scores without a second sky cube."""
import argparse
from contextlib import nullcontext
from pathlib import Path
from time import monotonic
import zipfile
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .compact import write_npz, write_csv, signature
from . import shift_plate as sp
from .velocity_proxy import load as proxy
from .velocity_stats import groups
from .sky_shifts import RA, NEAR, load, sample, PIVOT, FOLDER, OUT
from .ilc_cov import strips
from .velocity_aperture import integrate

REGIONS=FOLDER/'compact'/'offset'
NR,NF=len(sp.R),len(sp.FIELDS)
MODES=['usual','strict']
PAIRS=['near','far']
OFFSETS=[str(int(x)) for x in RA[1:]]+PAIRS
NCASE=len(OFFSETS)


def reduce_plate(z,q,valid,strict):
    """Totals over galaxies before division by the contributing galaxy count."""
    n=len(q)
    if z.shape!=(n,len(RA),NR,NF) or not np.isfinite(q).all():
        raise ValueError('plate dimensions')
    if not valid[:,0].all() or (strict&~valid).any():
        raise ValueError('invalid reference mask')
    if not np.array_equal(np.isfinite(z),np.broadcast_to(valid[:,:,None,None],z.shape)):
        raise ValueError('plate validity')
    a=np.where(valid[:,:,None,None],z,0.).reshape(n,len(RA),-1).astype(float)
    sums=np.empty((2,NCASE,2,NR*NF),float)
    count=np.empty((2,NCASE),np.int64)
    for m,mask in enumerate([valid,strict]):
        use=mask[:,1:] & mask[:,:1]
        count[m,:len(RA)-1]=use.sum(axis=0)
        w=q[:,None]*use
        sums[m,:len(RA)-1,0]=w.T@a[:,0,:]
        sums[m,:len(RA)-1,1]=np.einsum('ij,ijk->jk',w,a[:,1:,:])
        for j,(ix,minimum) in enumerate([(slice(1,NEAR),4),(slice(NEAR,len(RA)),6)]):
            flags=mask[:,ix]
            size=flags.sum(axis=1)
            take=mask[:,0] & (size>=minimum)
            k=len(RA)-1+j
            count[m,k]=take.sum()
            weight=q*take
            sums[m,k,0]=weight@a[:,0]
            v=flags*(weight/np.maximum(size,1))[:,None]
            sums[m,k,1]=np.einsum('ij,ijk->k',v,a[:,ix])
    return count,sums.reshape(2,NCASE,2,NR,NF)


def block_plate(h,sky,u,d,valid,workers,chunk=2400):
    ans=np.full((len(d),len(RA),NR,NF),np.nan,'f4')
    order=np.argsort(d.dec.values,kind='stable')
    for start in range(0,len(d),chunk):
        sel=order[start:start+chunk]
        col,row=np.nonzero(valid[sel].T)
        ix=sel[row]
        values,_=integrate(h,sky[:4],(d.ra.values[ix]+RA[col]/60.)%360.,
                           d.dec.values[ix],radii=sp.R,workers=workers)
        ans[ix,col]=values*u[:4]
    return ans


def survey(tag,workers=4):
    start=monotonic()
    d=sample(tag)
    footprint,clear=load(tag,d)
    valid=(footprint>0)&(clear>0)
    strict=valid&(clear==2)
    np.testing.assert_equal(strict[:,0],d.strict.values)
    data=proxy(tag,d)
    q=data['score'][:,0]
    obs=sp.read(tag,d)[:,:2]
    original=np.stack([sp.read_b(tag,d)[:,:2],obs[:,:,2],obs[:,:,0],obs[:,:,1]],axis=-1)
    del obs
    marker=signature(Path(__file__),Path(sp.__file__),Path('data/checksums.json'),
                     Path('data/range_checksums.json'),Path(__file__).with_name('velocity_aperture.cpp'),
                     tag,RA,sp.R,sp.FIELDS)
    idx=d.groupby('block').indices
    blocks=data['block']
    np.testing.assert_equal(blocks,np.array(sorted(idx)))
    files=[]
    for b in blocks:
        ix=idx[b]
        digest=signature(marker,int(b),q[ix],d.id.values[ix],d.ra.values[ix],d.dec.values[ix],
                         valid[ix],strict[ix],original[ix])
        files.append((REGIONS/f'{tag}_{b}.npz',digest))
    pending=any(not p.exists() for p,_ in files)
    # Only a complete, CRC-valid checkpoint is usable. Preserve the truncated ELG file.
    full=(sp.apertures(tag,d) if pending and sp.path(tag).is_file()
          and zipfile.is_zipfile(sp.path(tag)) else None)
    counts=[];totals=[];maxerr=[];sq=[]
    with (strips() if pending and full is None else nullcontext(None)) as maps:
        for j,(b,(target,key)) in enumerate(zip(blocks,files)):
            ix=idx[b]
            if not target.exists():
                a=(full[ix] if full is not None else
                   block_plate(*maps[:3],d.iloc[ix],valid[ix],workers))
                diff=a[:,0]-original[ix]
                np.testing.assert_allclose(a[:,0],original[ix],rtol=7.e-8,atol=5.e-9)
                n,v=reduce_plate(a,q[ix],valid[ix],strict[ix])
                write_npz(target,key=key,block=b,n=n,v=v,mx=np.abs(diff).max(axis=(0,1)),
                          ss=(diff**2).sum(axis=(0,1)))
            with np.load(target,allow_pickle=False) as ck:
                if str(ck['key'])!=key or ck['block']!=b:
                    raise ValueError('stale offset checkpoint '+str(target))
                counts.append(ck['n']);totals.append(ck['v'])
                maxerr.append(ck['mx']);sq.append(ck['ss'])
            if (j+1)%40==0:
                print(tag,j+1,len(blocks),round(monotonic()-start,2),flush=True)
    n=np.stack(counts)
    for m,mask in enumerate([valid,strict]):
        np.testing.assert_equal(n[:,m,:len(RA)-1].sum(axis=0),(mask[:,1:]&mask[:,:1]).sum(axis=0))
    checks=[dict(survey=tag,field=k,offsets=len(RA),sightlines=int(valid.sum()),n=len(d),
                 max_error=e,rms_error=r) for k,e,r in zip(sp.FIELDS,np.max(maxerr,axis=0),
                 np.sqrt(np.sum(sq,axis=0)/(len(d)*NR)))]
    return blocks,n,np.stack(totals),checks


def score(n,sums):
    count=n.sum(axis=0)
    regions=(n>0).sum(axis=0)
    if np.any(regions<3):
        raise ValueError('too few regions')
    mean=sums.sum(axis=0)/count
    influence=(sums-n*mean)/count
    err=np.linalg.norm(influence,axis=0)*np.sqrt(regions/(regions-1))
    return count,regions,mean,influence,err


def max_test(z,t,draws=65536,seed=982346):
    """Shared sign over sky cells; use observed cluster SE as fixed multiplier scale."""
    rng=np.random.default_rng(seed)
    maxstat=[]
    for i in range(0,draws,512):
        w=2.*rng.integers(0,2,(min(draws-i,512),len(z)),dtype=np.int8)-1.
        maxstat.extend(np.abs(w@z).max(axis=1))
    maximum=np.sort(maxstat)
    adjusted=(1+draws-np.searchsorted(maximum,np.abs(t),side='left'))/(1+draws)
    return adjusted,np.quantile(maximum,[.5,.9,.95,.99])


def summarize(tables):
    common=np.unique(np.concatenate([x[0] for x in tables.values()]))
    rows=[];geography=[];standardized=[];indices=[]
    for tag,(block,n,v,_) in tables.items():
        for m,level in enumerate(MODES):
            for j,label in enumerate(OFFSETS):
                size=n[:,m,j]
                for i,r in enumerate(sp.R):
                    for l,field in enumerate(sp.FIELDS):
                        obs=v[:,m,j,:,i,l]
                        both=np.column_stack((obs,obs[:,0]-obs[:,1]))
                        count,nreg,y,S,se=score(size[:,None],both)
                        info=dict(survey=tag,mask=level,offset=label,radius=r,field=field,
                                  n=count.item(),regions=nreg.item())
                        row=info.copy()
                        for k,key in enumerate(['center','offset','difference']):
                            row[key+'_mean']=y[k]
                            row[key+'_se']=se[k]
                            row[key+'_t']=y[k]/se[k]
                            row[key+'_p']=2.*student.sf(abs(y[k]/se[k]),nreg.item()-1)
                        if label not in PAIRS:
                            z=np.zeros(len(common))
                            z[np.searchsorted(common,block)]=S[:,1]/se[1]
                            standardized.append(z)
                            indices.append(len(rows))
                        else:
                            for labs,grouped in groups(S,block):
                                scale=np.linalg.norm(grouped,axis=0)*np.sqrt(len(grouped)/(len(grouped)-1))
                                geography.append(dict(**info,width=labs['width'],grid_offset=labs['offset'],groups=len(grouped),
                                            offset_t=y[1]/scale[1],difference_t=y[2]/scale[2]))
                        rows.append(row)
    z=np.column_stack(standardized)
    if z.shape[1]!=1536:
        raise ValueError('displacement family size')
    summary=pd.DataFrame(rows)
    test=summary.loc[indices,'offset_t'].values
    prob,limits=max_test(z,test)
    summary.loc[indices,'max_p']=prob
    k=np.argmax(abs(test))
    maximum=dict(draws=65536,comparisons=len(indices),cells=len(common),t_max=abs(test[k]),
                 p=prob[k],q50=limits[0],q90=limits[1],q95=limits[2],q99=limits[3])
    print('maximum',maximum,summary.loc[indices[k]].to_dict())
    return summary,pd.DataFrame(geography),pd.DataFrame([maximum])


def main(workers=4):
    tables={k:survey(k,workers) for k in PIVOT}
    checks=pd.DataFrame([c for t in tables.values() for c in t[3]])
    write_csv(OUT/'shift_plate.csv',checks)
    for name,frame in zip(['profiles','geography','max'],summarize(tables)):
        write_csv(OUT/f'shift_{name}.csv',frame)


if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--workers',type=int,default=4,choices=range(1,7))
    main(**vars(a.parse_args()))
