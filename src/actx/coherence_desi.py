"""Separated sky and new catalog. Only the original Z11a coverage is needed to split."""
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import coherence_data as cd
from .compact import signature,write_csv

cg,c,cm,rl,OUT=cd.cg,cd.c,cd.cm,cd.rl,cd.OUT
BASE=rl.vd.FOLDER/'compact'/'coherence_desi'
SAMPLES={'low':(.40,.70),'high':(.75,1.10)}
SKIES=['far','rest']
MASK=['gas','clear']
EXPECTED={('low','far'):(43546,61),('high','far'):(46456,65),
          ('low','rest'):(147560,145),('high','rest'):(155222,152)}


def split(d,original,radius=1.5):
    x=c.points(d.ra.values,d.dec.values)
    tree=cKDTree(x[original])
    distances=tree.query(x,workers=4)[0]
    return distances>2*np.sin(np.deg2rad(radius)*.5)


def candidates(table):
    d=cg.grid()
    original=d.block.isin(table['block'][cm.mask(table,'main')]).values
    d['far']=split(d,original)
    if d.far.to_numpy()[original].any():
        raise ValueError('overlapping grid positions')
    h,g=rl.vd.grid('mask4')
    wide=rl.vd.check(h,g,d,15.)
    del h,g
    a=d[wide].copy()
    ok,strict=cd.cleared(a)
    a['strict']=strict
    return a[ok].copy()


def eligible(d,counts):
    e=pd.DataFrame(dict(block=d.block.to_numpy(),cover=counts[:,:7].sum(axis=1)))
    b=e.groupby('block',sort=True).cover.agg(['size','mean'])
    b=b[(b['size']>=300)&(b['mean']>=30.)]
    v={'block':b.index.to_numpy(),'coverage':b['mean'].to_numpy()}
    return d.block.isin(v['block']).values,v


def assemble(sample,sky,centers,spectra,maps,metadata):
    m=centers.far.to_numpy()==(sky=='far')
    d=centers.loc[m]
    t=c.Sample(spectra,SAMPLES[sample]).count(d)
    valid,table=eligible(d,t)
    a=d.loc[valid]
    n,x=c.observations(t[valid])
    y=maps[m][valid]
    result={}
    print(sample,sky,len(a),'apertures, support',np.sum(n>=2),len(table['block']),flush=True)
    if (np.sum(n>=2),len(table['block']))!=EXPECTED[sample,sky]:
        raise ValueError('precheck mismatch')
    for name,keep in [('gas',np.ones(len(a),bool)),('clear',a.strict.values)]:
        s=cd.pack(a,table,n,x,y,keep)
        result[name]=dict(s,**metadata)
    return result


def load():
    start=monotonic()
    table=cg.data(pd.read_csv(OUT/'cmass_manifest.csv'),'grid','act')
    base=signature(Path(__file__),cd.dependencies(),*table.values(),SAMPLES)
    samples=centers=y=None
    result={}
    for tracer,(lo,hi) in SAMPLES.items():
        for sky in SKIES:
            keys={k:signature(base,tracer,sky,k) for k in MASK}
            paths={k:BASE/f'{tracer}_{sky}_{k}.npz' for k in MASK}
            if not all(p.exists() for p in paths.values()):
                if samples is None:
                    cg.dependencies()
                    cd.verified_inputs()
                    centers=candidates(table)
                    print('eligible positions',len(centers),round(monotonic()-start,1),flush=True)
                    y,metadata=cd.thermal(centers,np.ones(len(centers),bool))
                    print('integration',metadata,round(monotonic()-start,1),flush=True)
                    samples=cg.cd.spectra('lrg')
                data=samples[(samples.z>lo)&(samples.z<hi)]
                group=assemble(tracer,sky,centers,data,y,metadata)
                for k,t in group.items():
                    if not paths[k].exists():
                        cd.store(paths[k],keys[k],k,t)
            for k in MASK:
                t=cd.read(paths[k],keys[k],k)
                if sky=='far' and np.isin(t['block'],table['block'][cm.mask(table,'main')]).any():
                    raise ValueError('expected disjoint sky blocks')
                result[tracer,sky,k]=t
                print(tracer,sky,k,len(t['block']),t['n'].sum(),round(monotonic()-start,1),flush=True)
    return result


def audit(items):
    rows=[]
    for (sample,sky,mask),t in items.items():
        rows.append(dict(sample=sample,sky=sky,mask=mask,grid=t['original'][0],valid=t['original'][1],
            blocks=len(t['block']),n=t['n'].sum(),strata=t['groups'].sum(),support=t['active'].sum(),
            mean_count=t['gals'].sum()/t['n'].sum(),max_count=t['peak'].max(),
            mean_score=t['companions'].sum()/t['n'].sum(),pair_incidence=round(t['pairs'].sum()),
            small=t['small_n'].sum(),**{k:v.item() for k,v in t.items() if not v.ndim}))
    write_csv(OUT/'companion_sample.csv',pd.DataFrame(rows))


if __name__=='__main__':
    audit(load())
