"""Z9a. Restrict the optical and CMB tests by rest-wavelength separation."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_sky as cs, cmass_project as cp, cmass_grid as cg
from . import selection_optical as so, selection_counts as sc
from .compact import signature,write_csv,write_npz
from .inference import holm

C=299792.458
OII=(3727.092+3729.875)/2
LINES={'Hbeta':4862.68,'OIII4960':4960.295,'OIII5008':5008.24,'Halpha':6564.61}
FG=(.43,.70)
CLEAN=(1.35,1.47)
OUT=cg.OUT
BASE=cg.rl.vd.FOLDER/'compact'/'line_window'


def bounds():
    rows=[]
    for key,w in LINES.items():
        lo,hi=(1+np.array(FG))*w/OII-1.
        if hi<CLEAN[0]:
            gap=C*np.log((1+CLEAN[0])/(1+hi))
        elif lo>CLEAN[1]:
            gap=C*np.log((1+lo)/(1+CLEAN[1]))
        else:
            raise ValueError('line overlaps nominal gap')
        rows.append(dict(line=key,vacuum=w,lower=lo,upper=hi,gap=gap))
    return pd.DataFrame(rows)


def elgs():
    # Full Z5b sample, including non-microwave regions.
    d=sc.vd.catalog('elg')
    d=d[d.z>1.2].copy()
    d['block']=sc.vd.cells(d)
    d=d[d.groupby('block').z.transform('size')>=300]
    d=d.sort_values('block',kind='stable',ignore_index=True)
    d['tracer']=1
    return sc.dm.enrich(d)


def selections(d):
    z=d.z.values
    match=np.zeros(len(d),bool)
    for row in bounds().itertuples():
        match|=(z>row.lower)&(z<row.upper)
    yield 'all',np.ones(len(z),bool)
    yield 'gap',(z>CLEAN[0])&(z<CLEAN[1])
    yield 'sky',(z>1.31)&(z<1.33)
    yield 'match',match


def optical():
    d=elgs()
    r=sc.reference('cmass')
    edges=sc.sr.EDGES
    ref=sc.sr.Counts(r.ra.values,r.dec.values,r.w.values)
    counts=[]
    for i in range(0,len(d),100000):
        a=d.iloc[i:i+100000]
        x=ref.count(a.ra.values,a.dec.values)
        counts.append(x[:,:,0].copy())
    data=np.concatenate(counts)
    del counts
    rows=[]
    for name,mask in selections(d):
        ok=(d.block.map(d[mask].groupby('block').size()).fillna(0).values>=300)&mask
        a=d.loc[ok]
        b,i=np.unique(a.block.values,return_inverse=True)
        v,_,_,_=sc.lr.strata(a)
        w=np.stack([np.ones(len(a)),a.weight.values,v-1.],axis=1)
        array=np.empty((len(b),3,len(edges)-1))
        cnt=data[ok]
        for j in range(3):
            for k in range(len(edges)-1):
                array[:,j,k]=np.bincount(i,cnt[:,k]*w[:,j])
        xp=np.stack([np.bincount(i,x) for x in w.T],axis=1)
        np.testing.assert_allclose(xp[:,2],0.,atol=1.e-8)
        for label in ('nominal','wide','inner','sub'):
            num,base=so.totals(array,edges,so.WINDOWS[label])
            y,s,j=so.ratio(np.column_stack([xp[:,:2],base,num]))
            info=dict(sample=name,window=label,n=len(a),supported=(base>0).sum())
            rows.extend(so.r.measure(info,so.TESTS,y,s,b,j,geographic=False))
    got=pd.DataFrame(rows)
    truth=pd.read_csv(OUT/'selection_optical.csv')
    ideal=truth[(truth.center=='elg_h')&(truth.reference=='cmass')&
                (truth.variant=='all')&(truth.width==6)]
    merged=got[got['sample']=='all'].merge(ideal,on=['field','window'],validate='one_to_one')
    if len(merged)!=20:
        raise ValueError('missing Z5b diagnostics')
    np.testing.assert_equal(merged.n.values,merged.centers.values)
    for k in ['value','se']:
        np.testing.assert_allclose(merged[k+'_x'],merged[k+'_y'],atol=2.e-11)
    return got


def inputs():
    f=pd.read_csv(OUT/'cmass_manifest.csv')
    grid={foot:cg.data(f,'grid',foot) for foot in cg.rl.FOOT}
    key=signature(cg.dependencies(),Path(cp.__file__),Path(__file__),OUT/'cmass_manifest.csv')
    d=cg.source('elg_high')
    d=d[(d.z>CLEAN[0])&(d.z<CLEAN[1])]
    d=d[d.groupby('block').z.transform('size')>=300]
    sky=ref=None
    parts={}
    start=monotonic()
    for foot in cg.rl.FOOT:
        cut=grid[foot]['block'][cs.m.mask(grid[foot],'main')]
        a=d[d.block.isin(cut)]
        ident=signature(key,foot,*[a[k].values for k in a])
        dest=BASE/(foot+'.npz')
        if not dest.exists():
            if sky is None:
                sky=dict(act=cg.rl.maps.release(),external=cg.rl.sp.maps())
                cg.rl.maps.validate(sky['act'])
                ref=cg.reference_sample()
            records=[]
            for t in cg.rl.batches(a):
                u,x=cp.matrix_rows(t,foot,sky,ref)
                if u is not None:
                    block=cp.quantities(u,x)
                    if block:
                        records.append(block)
            arrays={k:np.concatenate([r[k] for r in records]) for k in records[0]}
            write_npz(dest,ident=ident,**arrays)
        with np.load(dest,allow_pickle=False) as z:
            if str(z['ident'])!=ident:
                raise ValueError('stale wavelength window')
            u={k:z[k] for k in ('sizes','scatter','block')}
        if (not np.isfinite(u['scatter']).all() or u['sizes'][:,0].min()<300 or
            not np.isin(u['block'],cut).all() or len(u['block'])!=len(np.unique(u['block']))):
            raise ValueError('invalid new sightline support')
        parts[foot]=u
        print(foot,len(a),u['sizes'].sum(axis=0),round(monotonic()-start,2),flush=True)
    return grid,parts


def analyze(grid,parts):
    rows=[]
    checks=[]
    for foot,part in parts.items():
        b=part['block']
        n=part['sizes'][:,0]
        key=dict(footprint=foot,n=n.sum(),active=part['sizes'][:,1].sum(),strata=part['sizes'][:,2].sum())
        for variant in ['main','outer']:
            for field in [k.lower() for k in cg.rl.CHANNELS[foot]]:
                for mode,optical,lensing in [('center','center','center'),('paired','paired','paired'),
                                               ('control','center','control')]:
                    s=cs.project(part,foot,variant,field,optical,lensing)
                    e=cs.z.stats(b,n,s)
                    info=dict(**key,variant=variant,field=field,mode=mode)
                    core=variant=='main' and field in cs.SCIENCE[foot] and mode!='control'
                    rows.extend(cs.m.describe(e,info,geo=core))
                    if mode=='center' and field in cs.SCIENCE[foot]:
                        checks.extend(dict(**info,**v) for v in cs.z.crossfit(b,n,s))
                    if field=='mv_low' and mode=='paired':
                        other=cs.m.OTHER[foot]
                        model=cs.m.fit(grid[other],other,'mv_low',variant)
                        test=cs.z.joint(model,b,n,s)
                        rows.extend(cs.m.describe(test,info))
    data=pd.DataFrame(rows)
    for mode,quantity in [('center','parallel'),('paired','observed')]:
        ix=((data.width==6)&(data.variant=='main')&(data['mode']==mode)&
           (data.quantity==quantity)&data.field.isin(['mv_low','pol_low']))
        if ix.sum()!=3:
            raise ValueError('wavelength projection family')
        data.loc[ix,'holm']=holm(student.sf(data.t[ix],data.df[ix]))
    return data,pd.DataFrame(checks)


def main():
    geometry=bounds()
    print(geometry.to_string(index=False),flush=True)
    write_csv(OUT/'line_bounds.csv',geometry)
    table=optical()
    write_csv(OUT/'line_optical.csv',table)
    print(table[(table.window=='nominal')&table.field.isin(['exact','unit'])][
          ['sample','n','field','value','se','t']].to_string(index=False),flush=True)
    results,checks=analyze(*inputs())
    write_csv(OUT/'line_lensing.csv',results)
    write_csv(OUT/'line_refits.csv',checks)
    print(results[results.holm.notna()][['footprint','field','n','mode','quantity','value','se','t','holm']].to_string(index=False))


if __name__=='__main__':
    main()
