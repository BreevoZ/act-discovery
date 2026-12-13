"""Z8b. Measure the optical component of a conditional mark using galaxy sightlines."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cmass_project as cp, cmass_moments as cm, cmass_grid as cg
from .compact import write_csv
from .inference import holm
from .ratios import fieller

OUT=cg.OUT
MV='mv_low'


def extract(part,grid,foot,variant,field,view='paired'):
    """Order regressors, mark, response. Predictor is always the paired counts."""
    use=np.isin(part['block'],grid['block'][cm.mask(grid,variant)])
    a=cm.matrix(foot,field,variant)
    a[:,-1]=cm.matrix(foot,field,variant,view)[:,-1]
    t=np.zeros((a.shape[0]+1,a.shape[1]+1))
    t[:-1,:-2]=a[:,:-1]
    t[-1,-2]=1.
    t[:-1,-1]=a[:,-1]
    return part['block'][use],part['sizes'][use],t.T@part['scatter'][use]@t


def pieces(s):
    return s[...,:-2,:-2],s[...,:-2,-2:]


def projection(area,s):
    # No lensing information enters the first column of coefficients.
    g,c=pieces(s)
    beta=np.linalg.solve(g,c)
    v=(beta[:,:,0]*c[:,:,1]).sum(axis=1)/area
    other=(beta[:,:,1]*c[:,:,0]).sum(axis=1)/area
    np.testing.assert_allclose(v,other,rtol=1.e-9,atol=2.e-13)
    captured=(beta[:,:,0]*c[:,:,0]).sum(axis=1)/s[:,-2,-2]
    y=s[:,-2,-1]/area
    return dict(observed=y,parallel=v,residual=y-v,mark_fraction=captured)


def stats(block,n,s):
    total=s.sum(axis=0)
    size=n.sum()
    if np.linalg.cond(total[:-2,:-2])>1e5 or np.linalg.eigvalsh(total[:-2,:-2]).min()<=0:
        raise ValueError('rank deficiency')
    z=projection(np.array([size]),total[None])
    names=list(z)
    def pack(d):
        return np.column_stack([d[k] for k in names])
    v=pack(z)[0]
    h=pack(projection(size+1j*1.e-20*n,total+1j*1.e-20*s)).imag/1.e-20
    j=pack(projection(size-n,total-s))
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=1.e-11)
    if not 0.<=v[-1]<=1.:
        raise ValueError('mark projection outside unit interval')
    common=np.ones(len(block),bool)
    return cm.Estimate(block,common,common,names,v,h,j)


def forecast(beta,u):
    p=beta.shape[1]+2
    s=u[:,1:].reshape(-1,p,p)
    v=projection(u[:,0],s)['parallel']
    pred=np.sum(beta*s[:,:-2,-2],axis=1)/u[:,0]
    return dict(forecast=pred,excess=v-pred)


def joint(cal,b,n,s):
    return cm.joint(cal,b,np.column_stack([n,s.reshape(len(s),-1)]),forecast)


def folds(b,n,s,width=6.,offset=0.):
    """Fit using all other areas. Return refitted delete-one estimates by fold."""
    target=cm.merge_blocks(b,width,offset)
    labels,i=np.unique(target,return_inverse=True)
    k=len(labels)
    if k<4:
        raise ValueError('too few geographic folds')
    v=np.zeros((k,*s.shape[1:]))
    np.add.at(v,i,s)
    mass=np.bincount(i,n)
    base=v.sum(axis=0)
    # Evaluate all deletion scenarios at once. A deleted fold has zero test weight.
    deleted=np.concatenate([np.zeros_like(v[:1]),v])
    pool=base-v[None]-deleted[:,None]
    active=np.ones((k+1,k))
    ix=np.arange(k)
    active[1+ix,ix]=0.
    pool[1+ix,ix]=base
    a,c=pieces(pool)
    coefficients=np.linalg.solve(a,c)
    vals=(coefficients*pieces(v)[1][None,:,:,::-1]).sum(axis=2)
    test=np.einsum('ijk,ij->ik',vals,active)/(active@mass)[:,None]
    if not np.isfinite(test).all():
        raise ValueError('nonfinite cross-fit')
    return labels,test[0],test[1:]


def crossfit(b,n,s):
    for width,offset in [(6.,0.),(18.,0.),(18.,9.)]:
        f,val,j=folds(b,n,s,width,offset)
        se=j.std(axis=0)*np.sqrt(len(f)-1)
        for k,l in enumerate(['mark','lensing']):
            yield dict(width=width,offset=offset,trained=l,folds=len(f),value=val[k],
                       jack_se=se[k],t=val[k]/se[k],delete_min=j[:,k].min(),delete_max=j[:,k].max())


def intervals(d):
    e=d.subset(['parallel','observed'])
    v,k,df=cm.covariance(e)
    x,y=e.value
    kind,lo,hi=fieller(x,y,v,df+1)
    return dict(kind=kind,lo=lo,hi=hi,ratio=x/y,regions=k,cov=v[0,1])


def truth_check(truth,foot,tag,base,other):
    rows=truth[(truth.footprint==foot)&(truth.tag==tag)&(truth['case']=='main')&(truth.width==6)]
    for e,q in [(base,'observed'),(other,'forecast')]:
        z=e.subset([q])
        c,_,_=cm.covariance(z)
        row=rows[rows.quantity=='exact_'+q].iloc[0]
        np.testing.assert_allclose([z.value[0],np.sqrt(c[0,0])],[row.value,row.se],atol=5.e-10)


def configurations(foot):
    for variant in ['main','outer','plain','tight']:
        yield variant,variant,MV,'paired'
    for view in ['control','center']:
        yield view,'main',MV,view
    for code in cg.rl.CHANNELS[foot][1:]:
        yield code.lower(),'main',code.lower(),'paired'


def families(t):
    high=t.tag.isin(['elg_high','lrg_high'])&(t.width==6)
    for mode,num,selection in [
        ('direct',6,t['case'].isin(['main','pol_low'])&(t.quantity=='parallel')),
        ('calibration',4,(t['case']=='main')&(t.quantity=='excess')),
        ('null',4,t['case'].isin(['curl_low','diff_low'])&(t.quantity=='parallel'))]:
        ix=high&selection
        if ix.sum()!=num or not np.isfinite(t.t[ix]).all():
            raise ValueError('bad projection family')
        raw=student.sf(t.t[ix],t.df[ix]) if mode=='direct' else t.p[ix].values
        t.loc[ix,'family']=mode
        t.loc[ix,'test_p']=raw
        t.loc[ix,'holm']=holm(raw)
    return t


def analyze(grids,galaxies):
    truth=pd.read_csv(OUT/'cmass_signals.csv')
    rows=[]
    checks=[]
    ratios=[]
    cells=[]
    for (foot,tag),part in galaxies.items():
        target=cm.OTHER[foot]
        for case,variant,field,view in configurations(foot):
            b,sizes,s=extract(part,grids[foot],foot,variant,field,view)
            n=sizes[:,0]
            base=stats(b,n,s)
            meta=dict(footprint=foot,tag=tag,case=case,field=field,n=n.sum(),
                      active=sizes[:,1].sum(),strata=sizes[:,2].sum())
            rows.extend(cm.describe(base,meta,geo=(case=='main')))
            if case in ('main','outer','plain','tight','mv_long'):
                model=cm.fit(grids[target],target,field,variant)
                other=joint(model,b,n,s)
                rows.extend(cm.describe(other,meta))
                ratios.append(dict(**meta,**intervals(base)))
                if case=='main':
                    truth_check(truth,foot,tag,base,other)
                    for d in (base,other):
                        for kind,data in [('score',d.score),('delete',d.deleted)]:
                            z=pd.DataFrame(data,columns=d.names)
                            cells.append(z.assign(block=d.block,kind=kind,footprint=foot,
                                   tag=tag,design='direct' if d is base else 'joint'))
            if case in ('main','outer','pol_low','pp_low'):
                checks.extend(dict(**meta,**row) for row in crossfit(b,n,s))
    return (families(pd.DataFrame(rows)),pd.DataFrame(checks),pd.DataFrame(ratios),
            pd.concat(cells,ignore_index=True))


def main():
    tab,check,frac,cells=analyze(*cp.run())
    for name,d in [('values',tab),('crossfit',check),('ratios',frac),('cells',cells)]:
        write_csv(OUT/('cmass_projection_'+name+'.csv'),d)
    print(tab.loc[tab.family.notna(),['footprint','tag','case','quantity','value','se','t','holm']].to_string(index=False))
    show=tab[(tab.width==6)&(tab['case']=='main')&tab.quantity.isin(['mark_fraction','parallel'])]
    print(show[['footprint','tag','quantity','value','se','t']].to_string(index=False))
    print(frac[frac['case']=='main'][['footprint','tag','kind','ratio','lo','hi']].to_string(index=False))


if __name__=='__main__':
    main()
