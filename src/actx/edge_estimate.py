"""W3c. Report compensated conditional angular covariance with matched response kernels."""
import numpy as np
import pandas as pd
from .edge_fields import GRIDS,FINE,METRICS,archive,SETS
from .edge_project import BANDS,area,contrast
from .tracer_pair import OUT
from .conditional_analysis import holm
from .tracer_response import characterize

TERMS=['rr','re','ee']


def fields(tag):
    with np.load(archive(tag)) as f:
        np.testing.assert_equal(f['fine_edges'],FINE)
        np.testing.assert_equal(f['metrics'],METRICS)
        for k,edges in GRIDS.items():
            np.testing.assert_equal(f[k+'_edges'],edges)
        return {k:f[k] for k in f.files}


def angular_targets(f,mode):
    edges=GRIDS[mode]
    for k,(lo,hi) in BANDS.items():
        if lo<edges[0] and hi<=edges[0]:
            continue
        yield k,contrast(max(edges[0],lo),hi,edges)
    g=f[mode+'_mass'].copy()
    if mode=='uncut':
        yield 'isotropic',g
    else:
        # Redistribute the response of omitted separations within the science interval.
        g-=g.sum(axis=-1,keepdims=True)*area(edges[0],30.,edges)
        yield 'isotropic',g
        yield 'common_shape',np.broadcast_to(g.mean(axis=1,keepdims=True),g.shape)


def estimate(f,mode,target,index=0):
    cov=f[mode+'_cov']
    gram=f[mode+'_gram']
    score=f[mode+'_score'][...,index]
    g=np.broadcast_to(target,score.shape)
    c=np.einsum('...ij,...j->...i',cov,g)
    gap=np.max(abs(np.einsum('...ij,...j->...i',gram,c)-g),axis=-1)
    ok=(gap<=2.e-9).all(axis=1)
    y=(c*score).sum(axis=-1)
    var=(g*c).sum(axis=-1)*f['noise'][...,index]
    return y,var,ok,gap


def summarize(f,y,var,ok):
    n=f['n'][ok]
    w=n/n.sum()
    m=w@y[ok]
    s=w[:,None]*(y[ok]-m[None,:])
    v=(w*w)@var[ok]
    rec=characterize(m,s)
    rec.update(groups=ok.sum(),n=n.sum(),max_cell=w.max(),lost=(~ok).sum(),omitted=f['n'][~ok].sum())
    for j,k in enumerate(TERMS):
        rec[k+'_assignment']=np.sqrt(v[j])
    g=pd.DataFrame(s,index=f['block'][ok],columns=TERMS)
    g['share']=w
    return rec,g.rename_axis('block').reset_index()


def geometry(f,tag):
    """Responses expected for a common isotropic covariance at actual observed angles."""
    n=f['n']
    w=n/n.sum()
    g=f['fine'][...,2]
    h=f['fine'][...,3]
    v=f['counts']
    m=np.einsum('i,ijk->jk',w,g)
    s=np.einsum('i,ijk->jk',w,h)
    count=v.sum(axis=0)
    gtab=[dict(survey=tag,term=k,left=FINE[j],right=FINE[j+1],pairs=count[i,j],
               kernel=m[i,j],signal=s[i,j]) for i,k in enumerate(TERMS) for j in range(len(FINE)-1)]
    z=FINE.copy()
    z[-1]=1800.
    sep=.5*(z[:-1]+z[1:])
    rows=[]
    for family in ['gaussian','cauchy','tail']:
        for scale in [.5,1.,2.,3.,5.,10.,15.,20.,30.,60.,100.]:
            # Piecewise-constant covariance by fine window bin, for kernel diagnostics only.
            xi=dict(gaussian=np.exp(-.5*(sep/scale)**2),
                    cauchy=1./(1.+(sep/scale)**2),tail=(1.+(sep/scale)**2)**(-.4))[family]
            p=np.einsum('ijk,k->ij',g,xi)
            u=m@xi
            rho=u[1]/np.sqrt(u[0]*u[2]) if min(u[::2])>0. else np.nan
            valid=(p[:,0]>0.)&(p[:,2]>0.)
            rows.append(dict(survey=tag,model=family,scale=scale,rr=u[0],re=u[1],ee=u[2],rho=rho,
                             positive=w[valid].sum()))
    return rows,gtab


def run():
    rows=[]
    scores=[]
    checks=[]
    profiles=[]
    eq=[]
    for tag in SETS:
        f=fields(tag)
        calc,z=geometry(f,tag)
        checks.extend(calc)
        profiles.extend(z)
        y=f['fine'][...,3].sum(axis=-1)
        obs,s=summarize(f,y,np.full_like(y,np.nan),np.ones(len(y),bool))
        k=dict(survey=tag,grid='original',case='aperture',weight='main')
        ref=pd.read_csv(OUT/'ucenter_moments.csv')
        ref=ref[(ref.survey==tag)&(ref.case=='field')].iloc[0]
        np.testing.assert_allclose([obs[i] for i in TERMS],ref[TERMS].to_numpy(float),rtol=1.e-8,atol=1.e-10)
        rows.append(dict(**k,**obs))
        scores.append(s.assign(**k))
        for grid in GRIDS:
            for i,term in enumerate(TERMS):
                r=pd.DataFrame(f[grid+'_diagnostics'][:,i],columns=METRICS)
                eq.append(r.assign(survey=tag,grid=grid,term=term,block=f['block'],n=f['n'],
                                   difference=f['discrepancy'][:,i]))
            for case,g in angular_targets(f,grid):
                for j,weight in enumerate(['main','raw'] if grid=='main' else ['main']):
                    k=dict(survey=tag,grid=grid,case=case,weight=weight)
                    y,var,valid,err=estimate(f,grid,g,j)
                    rec,s=summarize(f,y,var,valid)
                    rows.append(dict(**k,**rec,gap=err[valid].max(),overall_gap=err.max()))
                    scores.append(s.assign(**k))
    t=pd.DataFrame(rows)
    sel=(t.grid=='main')&(t.weight=='main')&(t.case=='total')
    assert sel.sum()==2
    t.loc[sel,'holm']=holm(t.loc[sel,'det_p'].values)
    for name,df in dict(covariance=t,contribution=pd.concat(scores),geometry=pd.DataFrame(checks),
                        angular=pd.DataFrame(profiles),equations=pd.concat(eq)).items():
        df.to_csv(OUT/f'pairgraph_{name}.csv',index=False,float_format='%.12g')
    print(t[sel][['survey','rr','re','ee','rho','rho_se','det_t','holm','lost']].to_string(index=False))


if __name__=='__main__':
    run()
