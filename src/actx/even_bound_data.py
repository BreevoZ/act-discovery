"""Z24. Build and lock new weights from the optical design only."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from time import monotonic
import numpy as np
import pandas as pd
from . import even_bound as b,shell_motion as k,velocity_proxy as vp,velocity_data as vd
from . import patch_velocity as px
from .compact import signature,write_csv
from .pair_reference import cached

BASE=vd.FOLDER/'compact'/'even_bound'
OUT=vd.OUT
CHUNK=6
WORKERS=3
INFO=['n','sites','pairs','nh','distance','exposure','edge','energy','walk','transport',
      'angular','abs_r','abs_f','peak','steps','residual','walk_gain','linear','sign',
      'abs','even','cube','threshold','degree','tail','fourth']


def sample():
    tab=vd.sample('lrg')
    q=vp.load('lrg',tab)['score'][:,0]
    if not np.isfinite(q).all() or np.any(tab.kind>=100) or np.any(tab.kind<0):
        raise ValueError('LRG sample')
    return tab,q


def key():
    return signature(*[Path(s.__file__) for s in (b,b.graph,k,vp,vd,px)],Path(__file__),
                     vd.path('lrg'),vp.path('lrg'),b.GRID,INFO,CHUNK)


def fit(tab,q,grid=b.GRID,band='primary'):
    if (q==0.).any() or len(tab)!=len(q):
        raise ValueError('proxy')
    x=k.coords(tab)
    lo,hi,gap,eta=b.graph.BANDS[band]
    if eta!=1.:
        raise ValueError('reuse penalty')
    e=b.graph.subset(b.graph.candidates(x,hi),len(q),lo,hi,gap)
    z,_=b.graph.nuisance(tab,q)
    metric=b.Metric(e,z)
    m=abs(q)
    order=b.Order(m,b.strata(tab))
    info=[]
    rs=[]
    for lam in grid:
        sol=b.optimize(metric,q,order,lam)
        r=sol.r
        f=sol.f
        transport,walk=order.measure(r)
        adversary=order.adversary(r)
        row=[len(q),(e.degree>0).sum(),len(e.i),len(order.start),order.delta.sum(),
             sol.exposure,sol.edge,sol.endpoint,walk,transport,abs(f)@e.theta,abs(r).sum(),
             abs(f).sum(),abs(r).max(),sol.steps,sol.residual,r@adversary,r@q,r@np.sign(q),
             r@m,r@np.minimum(m*m,9.),r@(np.minimum(m,3.)**3),
             r@(m>=1.5),r@np.log1p(e.degree),r@(q*(m>=3.)),(r**4).sum()]
        if (len(row)!=len(INFO) or not np.isfinite(row).all() or
            abs(r@np.sign(q))>1.e-7 or abs(r@adversary-transport)>1.e-7):
            raise ArithmeticError('optical summaries')
        info.append(row)
        rs.append(r)
    return np.array(info),np.column_stack(rs)


def prepare():
    start=monotonic()
    tab,q=sample()
    stamp=key()
    by=tab.groupby('block').indices
    blocks=np.array(sorted(by))
    ixs={j:by[j][q[by[j]]!=0.] for j in blocks}
    weights=np.zeros((len(q),len(b.GRID)))
    summary=[]
    with ThreadPoolExecutor(max_workers=WORKERS) as pool:
        def solve(j):
            ix=ixs[j]
            return fit(tab.iloc[ix],q[ix])
        for first in range(0,len(blocks),CHUNK):
            batch=blocks[first:first+CHUNK]
            ids=np.concatenate([ixs[b0] for b0 in batch])
            def build():
                v=list(pool.map(solve,batch))
                return dict(block=batch,info=np.stack([r[0] for r in v]),
                            w=np.vstack([r[1] for r in v]))
            dest=BASE/f'optical_{first:04d}.npz'
            new=not dest.exists()
            a=cached(dest,signature(stamp,batch,ids),build)
            np.testing.assert_array_equal(a['block'],batch)
            weights[ids]=a['w']
            summary.append(a['info'])
            if new:
                print('ordered',first+len(batch),'of',len(blocks),round(monotonic()-start,1),flush=True)
    x=np.concatenate(summary)
    info=dict(zip(INFO,x.transpose(2,0,1)))
    ref=pd.read_csv(OUT/'angular_pair_regions.csv',
                    usecols=['method','block','n','pairs','sites','energy','angular','exposure'])
    ref=ref[ref.method=='sign'].sort_values('block')
    np.testing.assert_array_equal(ref.block,blocks)
    for name in ['n','pairs','sites','energy','angular','exposure']:
        np.testing.assert_allclose(info[name][:,0],ref[name],atol=1.e-7,rtol=1.e-8)
    np.testing.assert_allclose(q@weights,info['exposure'].sum(axis=0),atol=1.e-6)
    np.testing.assert_allclose((weights*weights).sum(axis=0),info['energy'].sum(axis=0),atol=1.e-6)
    expected=info['edge']+info['energy']+np.array(b.GRID)*info['walk']
    np.testing.assert_allclose(expected,info['exposure'],atol=2.e-6,rtol=1.e-6)
    if np.diff(info['exposure'],axis=1).max()>1.e-6:
        raise ArithmeticError('penalty increased information in graph metric')
    return tab,q,blocks,ixs,info,weights


def selected(info):
    den=info['exposure'].sum(axis=0)
    return b.choose(den**2/info['energy'].sum(axis=0),info['transport'].sum(axis=0)/den)


def locked(info):
    a=pd.read_csv(OUT/'even_bound_design.csv')
    j=selected(info)
    if list(a.penalty)!=list(b.GRID) or np.flatnonzero(a.chosen).tolist()!=[j]:
        raise ValueError('unlocked optical design')
    np.testing.assert_allclose(a.exposure,info['exposure'].sum(axis=0),rtol=1.e-10)
    return j


def run():
    _,q,blocks,ixs,info,weights=prepare()
    choose=selected(info)
    total={k:x.sum(axis=0) for k,x in info.items()}
    den=total['exposure']
    eff=den**2/total['energy']
    bound=total['transport']/den
    common=b.Order(abs(q),np.zeros(len(q),int))
    rows=[]
    for j,lam in enumerate(b.GRID):
        u=common.measure(weights[:,j])[0]/den[j]
        if u>bound[j]+1.e-8:
            raise ArithmeticError('pooling increased maximum bias')
        row=dict(penalty=lam,chosen=j==choose,n=int(total['n'][j]),strata=int(total['nh'][j]),
                 exposure=den[j],effective=eff[j],retained=eff[j]/eff[0],fraction=eff[j]/total['n'][j],
                 peak=info['exposure'][:,j].max()/den[j],
                 max_steps=info['steps'][:,j].max(),residual=info['residual'][:,j].max(),
                 bound=bound[j],ratio=bound[0]/bound[j],common=u,
                 cauchy=np.sqrt(total['walk'][j]*total['distance'][j])/den[j],
                 angular=total['angular'][j]/den[j],kish=total['energy'][j]**2/total['fourth'][j],
                 l1_galaxy=total['abs_r'][j]/den[j],l1_edge=total['abs_f'][j]/den[j])
        row.update({k:total[k][j]/den[j] for k in INFO[16:-1]})
        if row['cauchy']<bound[j]-1.e-9:
            raise ArithmeticError('Cauchy')
        rows.append(row)
    t=pd.DataFrame(rows)
    rec=pd.DataFrame([dict(block=block,penalty=lam,**{k:x[i,j] for k,x in info.items()})
                 for i,block in enumerate(blocks) for j,lam in enumerate(b.GRID)])
    write_csv(OUT/'even_bound_regions.csv',rec)
    write_csv(OUT/'even_bound_design.csv',t)
    if locked(info)!=choose:
        raise ArithmeticError('selection')
    print(t[['penalty','chosen','effective','retained','peak','bound','ratio','common',
             'angular','abs','even','tail','max_steps','residual']].to_string(index=False))


if __name__=='__main__':
    run()
