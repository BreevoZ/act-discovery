"""Z31. Real LRGs and two halves of the existing DESI DR1 reference realization."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from . import pair_grid as grid,random_centers as rc
from .compact import signature,write_csv
from .pair_reference import cached

s,c,vd,pr,cell=rc.s,rc.c,rc.vd,rc.pr,rc.cell
BASE=c.BASE/'pair_field'
SEED=713046
COLUMNS=['id','ra','dec','chi','z','kind','weight','list_id']
SPECTRA=['ra','dec','chi','list_id','weight']


def split(n,rng):
    return np.where(rng.random(n)<.5,1,2).astype(np.int8)


def random_label(tab,labels):
    first=-tab.id.to_numpy()-1
    cap,k=np.divmod(first,10**9)
    if first.min()<0 or cap.max()>1 or not np.array_equal(cap==0,tab.north.values):
        raise ArithmeticError('random identity')
    y=np.empty(len(tab),np.int8)
    for j,row in enumerate(labels):
        sign=cap==j
        y[sign]=row[k[sign]]
    return y


def factors(parts):
    total=np.zeros(3)
    for part in parts:
        total+=np.bincount(part.list_id.values,weights=part.weight.values,minlength=3)
    if not np.isfinite(total).all() or total.min()<=0.:
        raise ValueError('empty weighted survey')
    return total[0]/total


def eligibility(rows,h,block):
    use=rows.block.isin(block).to_numpy()
    ok=use&c.clearance(rows,'lrg',grid.DISTANCE)
    belt=ok&cell.clearance(h,rows.dec.values,rows.chi.values)
    return belt


def real():
    full=c.sources('lrg')
    sample=vd.sample('lrg')
    where=np.searchsorted(full.id.values,sample.id.values)
    if not full.id.is_monotonic_increasing or len(full)!=2138627 or len(sample)!=1137671:
        raise ValueError('LRG input')
    for col in ['id','z','ra','dec','weight','chi','kind']:
        np.testing.assert_allclose(full[col].values[where],sample[col].values,
                                   rtol=1.e-13,atol=1.e-11)
    full['list_id']=np.int8(0)
    sample['list_id']=np.int8(0)
    return full[SPECTRA],sample[COLUMNS+['block']]


def read(h):
    data,sample=real()
    blocks=np.unique(sample.block)
    if len(blocks)!=216:
        raise ArithmeticError('base areas')
    anchor=[sample.loc[eligibility(sample,h,blocks)]]
    sources=[data]
    rng=np.random.default_rng(SEED)
    labels=[]
    for name in pr.RANDOMS:
        with fits.open(pr.raw(name),memmap=True) as f:
            labels.append(split(f[1].header['NAXIS2'],rng))
    for phase in rc.PARTS:
        tab,_=rc.rows(phase)
        valid=rc.mask(tab,phase)
        tab['chi']=c.linear.radial()(tab.z.values)
        tab['list_id']=random_label(tab,labels)
        sources.append(tab[SPECTRA])
        cand=tab.loc[valid,COLUMNS].reset_index(drop=True)
        del tab
        cand['block']=vd.cells(cand)
        anchor.append(cand.loc[eligibility(cand,h,blocks)].reset_index(drop=True))
        del cand
    if sum(len(t) for t in sources[1:])!=14346758:
        raise ValueError(('random population',list(map(len,sources))))
    a=pd.concat(anchor,ignore_index=True)
    del anchor
    if not a.id.is_unique or (a.weight<=0.).any() or not np.array_equal(a.id>=0,a.list_id==0):
        raise ValueError('mixed survey anchors')
    scale=factors(sources)
    a['q']=scale[a.list_id.values]*a.weight.values
    a.drop(columns='weight',inplace=True)
    info=[]
    count=np.zeros(3,int)
    power=np.zeros(3)
    mass=np.zeros(3)
    for frame in sources:
        ids=frame.list_id.values
        frame['q']=scale[ids]*frame.weight.values
        frame.drop(columns='weight',inplace=True)
        count+=np.bincount(ids,minlength=3)
        mass+=np.bincount(ids,weights=frame.q.values,minlength=3)
        power+=np.bincount(ids,weights=frame.q.values**2,minlength=3)
    np.testing.assert_allclose(mass,mass[0],rtol=1.e-10)
    for i,name in enumerate(grid.LISTS):
        take=a.list_id.values==i
        q=a.q.values[take]
        tile=a.kind.values[take]%10>=3
        n=a.block.values[take]
        z=a.z.values[take]
        info.append(dict(sample=name,survey=count[i],scale=scale[i],weight=mass[i],
               eff_survey=mass[i]**2/power[i],anchors=len(q),weighted=q.sum(),
               eff_anchors=q.sum()**2/(q@q),largest=q.max(),mean_z=q@z/q.sum(),
               high=(q@(z>=.75))/q.sum(),deep=(q@tile)/q.sum(),blocks=len(np.unique(n)),
               biggest=np.unique(n,return_counts=True)[1].max()))
    return a,blocks,sources,pd.DataFrame(info)


def signature_base():
    return signature(Path(__file__),Path(rc.__file__),Path(grid.__file__),
         Path(grid.__file__).with_suffix('.cpp'),Path(cell.__file__),
         Path(grid.compile_local.__code__.co_filename),pr.version(),c.key('lrg'),
         pr.BASE/'random_center.npz',rc.FOLDER/'complement_mask.npz',
         SEED,grid.LISTS,grid.WINDOWS,grid.KERNELS,grid.RADII,grid.INNER,grid.DISTANCE)


def prepare(h):
    start=monotonic()
    a,blocks,sources,info=read(h)
    print('anchors ready',len(a),round(monotonic()-start,1),flush=True)
    ref=grid.Grid(sources)
    del sources
    print('index ready',len(ref.rows),round(monotonic()-start,1),flush=True)
    return a,blocks,ref,info


def audits():
    pr.check_inputs(['mask4','sources4','inpaint4'])
    with s.so.ilc_cov.strips() as inputs:
        a,blocks,ref,info=prepare(inputs[0])
    check=[]
    rng=np.random.default_rng(463846)
    for j,name in enumerate(grid.LISTS):
        sel=np.flatnonzero(a.list_id.values==j)
        t=a.iloc[rng.choice(sel,5,replace=False)]
        ans=ref.measure(t.ra.values,t.dec.values,t.chi.values,threads=3)
        expected=np.stack([ref.brute(v.ra,v.dec,v.chi) for v in t.itertuples()])
        np.testing.assert_allclose(ans,expected,rtol=1.e-10,atol=2.e-9)
        check.append(abs(ans-expected).max())
    info['checked']=5
    info['max_error']=check
    info['bytes']=ref.rows.nbytes+ref.ptr.nbytes
    info['signature']=signature_base()
    print(info.drop(columns='signature').to_string(index=False))
    write_csv(c.OUT/'pair_field_catalog.csv',info)


def check(info):
    stored=pd.read_csv(c.OUT/'pair_field_catalog.csv')
    if not stored.signature.eq(signature_base()).all():
        raise ValueError('catalog provenance')
    np.testing.assert_array_equal(stored['sample'],info['sample'])
    for name in info:
        if name!='sample':
            np.testing.assert_allclose(stored[name],info[name],rtol=2.e-10,atol=1.e-9)


if __name__=='__main__':
    audits()
