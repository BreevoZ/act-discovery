"""Z30a. DESI DR1 LRG random centers, exact Z16 split and donor redshift audit."""
import numpy as np
import pandas as pd
from astropy.io import fits
from . import pair_reference as pr,moving_radius as s
from .compact import signature,write_csv
from .geometry import ARCMIN
from .selection_rings import points

c,vd,cell=s.c,s.c.vd,s.cell
FOLDER=c.BASE/'random_radius'
PARTS=['pilot','complement']
CAPS=['ngc','sgc']


def selection(rng,data,part):
    if part not in PARTS:
        raise ValueError('partition')
    hit=rng.random(len(data))<pr.RATE
    before=np.count_nonzero(hit if part=='pilot' else ~hit)
    subset=hit if part=='pilot' else ~hit
    use=subset&(data['Z']>.4)&(data['Z']<1.1)&(data['WEIGHT']>0.)
    return before,np.flatnonzero(use)


def rows(part):
    pr.check_inputs(pr.RANDOMS)
    rng=np.random.default_rng(pr.SEED)
    frames=[]
    count=[]
    for j,name in enumerate(pr.RANDOMS):
        if name!='lrg_'+CAPS[j]+'_random':
            raise ValueError('cap order')
        with fits.open(pr.raw(name),memmap=True) as f:
            d=f[1].data
            before,k=selection(rng,d,part)
            count.append([len(d),before,len(k)])
            tile=np.minimum(d['NTILE'][k].astype(int),4)+10*(d['PHOTSYS'][k]=='N').astype(int)
            kind=tile+20*(d['FRAC_TLOBS_TILES'][k]>=.9).astype(int)
            v=pd.DataFrame(dict(id=-(j*10**9+k+1),north=bool(j==0),ra=d['RA'][k].astype(float),
                dec=d['DEC'][k].astype(float),z=d['Z'][k].astype(float),weight=d['WEIGHT'][k].astype(float),
                kind=kind.astype(np.int16),donor=d['TARGETID_DATA'][k].astype(np.int64)))
            frames.append(v)
    a=pd.concat(frames,ignore_index=True)
    if not np.isfinite(a[['ra','dec','z','weight']].to_numpy()).all() or (a.id>=0).any():
        raise ValueError('random rows')
    return a,np.array(count)


def mask(a,part):
    if part=='pilot':
        if not (pr.BASE/'random_center.npz').is_file():
            raise ValueError('Z16 random coverage required')
        return pr.checked_mask(a)
    if part!='complement':
        raise ValueError('partition')
    stamp=signature(pr.version(),a.id.values,a.ra.values,a.dec.values)
    def build():
        pr.check_inputs(pr.d.d.MASKS)
        k=np.ones(len(a),bool)
        for key in pr.d.d.MASKS:
            h,prefix=vd.grid(key)
            radius=vd.WIDE if key=='mask4' else vd.RADIUS
            k[k]=vd.check(h,prefix,a.loc[k],radius)
            print(key,k.sum(),flush=True)
            del prefix
        return dict(n=len(k),bits=np.packbits(k))
    saved=pr.cached(FOLDER/'complement_mask.npz',stamp,build)
    if saved['n']!=len(a) or len(saved['bits'])!=(len(a)+7)//8:
        raise ValueError('mask sample')
    return np.unpackbits(saved['bits'],count=len(a)).astype(bool)


def donor_map():
    pr.check_inputs(['lrg_'+name for name in CAPS])
    values=[]
    for cap in CAPS:
        with fits.open(pr.raw('lrg_'+cap),memmap=True) as f:
            d=f[1].data
            values.append(pd.DataFrame(dict(id=d['TARGETID'].astype(np.int64),ra=d['RA'].astype(float),
                            dec=d['DEC'].astype(float),z=d['Z'].astype(float),weight=d['WEIGHT'].astype(float))))
    donors=pd.concat(values,ignore_index=True).set_index('id')
    if not donors.index.is_unique:
        raise ValueError('duplicate DESI target')
    return donors


def distances(tab,donors):
    idx=donors.index.get_indexer(tab.donor.values)
    if (idx<0).any():
        raise ValueError(('missing donor',int((idx<0).sum())))
    aux=donors.iloc[idx]
    dz=abs(tab.z.values-aux.z.values)
    if dz.max(initial=0.)>1.e-9:
        raise ValueError(('donor redshift',dz.max(),np.count_nonzero(dz>1.e-9)))
    p=points(tab.ra.values,tab.dec.values)
    q=points(aux.ra.values,aux.dec.values)
    dist=np.linalg.norm(p-q,axis=1)
    return dist,aux.weight.values>0.,dz


def selected(part,h,blocks):
    a,total=rows(part)
    flag=mask(a,part)
    info=[]
    tab=a.loc[flag].reset_index(drop=True)
    del a
    tab['block']=vd.cells(tab)
    tab['chi']=c.linear.radial()(tab.z.values)
    use=tab.block.isin(blocks).to_numpy()
    radial=use&c.clearance(tab,'lrg')
    belt=radial&cell.clearance(h,tab.dec.values,tab.chi.values)
    for i,name in enumerate(CAPS):
        k=tab.north.values==(i==0)
        info.append(dict(part=part,cap=name,parent=total[i,0],split=total[i,1],positive=total[i,2],
           center=k.sum(),areas=(k&use).sum(),radial=(k&radial).sum(),belt=(k&belt).sum()))
    tab=tab.loc[belt].reset_index(drop=True)
    donors=donor_map()
    dist=np.empty(len(tab))
    pos=np.zeros(len(tab),bool)
    delta=np.empty(len(tab))
    for j in range(0,len(tab),250000):
        k=slice(j,j+250000)
        dist[k],pos[k],delta[k]=distances(tab.iloc[k],donors)
    circle=2.*np.sin(.5*cell.maximum(tab.chi.values))
    tab['donor_near']=dist<=circle
    tab['donor_core']=dist<2.*np.sin(1.5*ARCMIN)
    for i,name in enumerate(CAPS):
        k=tab.north.values==(i==0)
        info[i].update(max_dz=delta[k].max(initial=0.),positive_donors=pos[k].sum(),
            unique_donors=tab.donor.values[k].size and tab.loc[k,'donor'].nunique(),
            near=(k&tab.donor_near.values).sum(),core=(k&tab.donor_core.values).sum())
    if part=='pilot' and (total[:,2].sum()!=1721481 or flag.sum()!=894226):
        raise ArithmeticError('changed pilot')
    print(part,len(tab),'donors in aperture',tab.donor_near.sum(),flush=True)
    return tab,pd.DataFrame(info)


def audit(part):
    parent=s.collect('lrg',read_only=True)
    blocks=parent['block'][parent['n'][:,0]>0]
    with s.so.ilc_cov.strips() as sky:
        tab,info=selected(part,sky[0],blocks)
    if len(tab)!=info.belt.sum() or not tab.id.is_unique:
        raise ArithmeticError('random positions')
    print(info.to_string(index=False))
    write_csv(c.OUT/f'random_centers_{part}.csv',info)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('part',choices=PARTS)
    audit(parser.parse_args().part)
