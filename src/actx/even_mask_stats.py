"""Z24f. Paired estimates over orientations and count-preserving subsamples."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_mask_data as d,even_mask_exact as ex
from .compact import write_csv
from .inference import group_sum,holm
from .cmass_moments import GEO,merge_blocks

VAR=[dict(field=f,radius=r) for f in d.FIELDS for r in d.RADII]
MASKS=['ordinary','strict']


def solve(x,y):
    """Group influence of a stack of ratios with geometry held fixed."""
    den=x[...,d.ID['exposure']]
    if (y.shape[:-1]!=den.shape or (den<0).any() or (den.sum(axis=0)<=0).any()
        or abs(y[den==0]).max(initial=0)>1.e-7):
        raise ValueError('invalid denominator')
    scale=den.sum(axis=0)[...,None]
    value=y.sum(axis=0)/scale
    influence=(y-den[...,None]*value[None])/scale
    np.testing.assert_allclose(influence.sum(axis=0),0.,atol=1.e-9)
    return value,influence,den>0


def geometry(x):
    a=dict(zip(d.META,np.moveaxis(x,-1,0)))
    total={k:v.sum(axis=0) for k,v in a.items()}
    norm=total['exposure']
    return dict(n=total['n'],vertices=total['sites'],edges=total['pairs'],
        exposure=norm,effective=norm**2/total['energy'],max_steps=a['steps'].max(axis=0),
        residual=a['residual'].max(axis=0),peak=a['exposure'].max(axis=0)/norm,
        active=(a['exposure']>0).sum(axis=0),
        **{k:total[k]/norm for k in ['transport','angular','tail','even']})


def error(infl,ok,g):
    """Unions of active areas for differences, retaining all paired influences."""
    n=(group_sum(ok,g)>0).sum(axis=0)
    if np.any(n<2):
        raise ValueError('too few groups')
    se=np.linalg.norm(group_sum(infl,g),axis=0)*np.sqrt(n/(n-1.))[...,None]
    if not np.isfinite(se).all() or np.any(se<=0):
        raise ArithmeticError('invalid error')
    return se,n


def contrast(beta,infl,ok,coef):
    if len(coef)!=beta.shape[0] or not np.any(coef):
        raise ValueError('invalid contrast')
    return coef@beta,np.einsum('i,kij->kj',coef,infl),ok[:,coef!=0.].any(axis=1)


def harmonics(angle):
    phi=np.deg2rad(2.*angle)
    m=len(phi)
    if m<3 or not np.allclose(np.diff(angle),180./m):
        raise ValueError('angular grid')
    diff=np.full(m,-1./(m-1))
    diff[0]=1.
    return dict(zero_minus_others=diff,mean=np.ones(m)/m,cos2=2.*np.cos(phi)/m,
                sin2=2.*np.sin(phi)/m)


def differences(b,s,o):
    return b[:,1]-b[:,0],s[:,:,1]-s[:,:,0],o.any(axis=2)

def angle_data(block,rot,meta):
    b,s,o=rot
    p,v,j=differences(b,s,o)
    grid=d.m.ANGLE
    out=[]
    dev=p-p.mean(axis=0)
    design=geometry(meta)
    for k,label in enumerate(MASKS+['change']):
        if k<2:
            value,inv,use=b[:,k],s[:,:,k],o[:,:,k]
        else:
            value,inv,use=p,v,j
        err,counts=error(inv,use,block)
        for i,a in enumerate(grid):
            row=dict(angle=a,mask=label,groups=counts[i])
            if k<2:
                row.update({key:y[i,k] for key,y in design.items()})
            for h,t in enumerate(VAR):
                out.append(dict(**row,**t,value=value[i,h],se=err[i,h]))
    # All comparisons use the same regional grid and share target observations.
    harm=harmonics(grid)
    quad=np.hypot(harm['cos2']@p,harm['sin2']@p)
    coarse=[]
    for kind,c in harm.items():
        val,inv,use=contrast(p,v,j,c)
        for width,offset in GEO:
            errors,n=error(inv,use,merge_blocks(block,width,offset))
            raw=2*student.sf(abs(val/errors),n-1)
            corr=holm(raw) if kind=='zero_minus_others' else np.full_like(raw,np.nan)
            for h,t in enumerate(VAR):
                coarse.append(dict(**t,kind=kind,width=width,offset=offset,groups=n,
                    value=val[h],se=errors[h],p=raw[h],holm12=corr[h],
                    ranklow=int(1+(p[1:,h]<p[0,h]).sum()),
                    rankabs=int((abs(dev[:,h])>=abs(dev[0,h])).sum()),
                    min=p[:,h].min(),max=p[:,h].max(),amplitude=quad[h]))
    return pd.DataFrame(out),pd.DataFrame(coarse)


def thinning(block,rot,thin,meta):
    b,v,o=rot
    t,u,h=thin
    actual=b[0,1]-b[0,0]
    zz=v[:,0,1]-v[:,0,0]
    both=o[:,0].any(axis=1)
    delta=t-b[0,0]
    err=u-v[:,0:1,0]
    ok=h|o[:,0:1,0]
    se,n=error(err,ok,block)
    summary=geometry(meta)
    rows=[]
    for i in range(len(t)):
        for k,obs in enumerate(VAR):
            rows.append(dict(**obs,rep=i,groups=n[i],value=t[i,k],change=delta[i,k],se=se[i,k],
                             **{key:y[i] for key,y in summary.items()}))
    # Center-referenced empirical ranks are descriptions of a fixed-sky simulation.
    center=delta.mean(axis=0)
    scatter=delta.std(axis=0,ddof=1)
    shock=actual-center
    hit=np.sum(abs(delta-center)>=abs(shock),axis=0)
    quant=np.quantile(delta,[.025,.975],axis=0)
    std=abs((delta-center)/scatter)
    zs=shock/scatter
    count=(std.max(axis=1)[:,None]>=abs(zs)).sum(axis=0)
    records=[]
    for width,offset in GEO:
        g=merge_blocks(block,width,offset)
        total,n0=error(zz,both,g)
        paired,n1=error(zz-err.mean(axis=1),both|ok.any(axis=1),g)
        avg,n2=error(err.mean(axis=1),ok.any(axis=1),g)
        raw=2*student.sf(abs(shock/paired),n1-1)
        for k,obs in enumerate(VAR):
            records.append(dict(**obs,width=width,offset=offset,reps=len(t),actual=actual[k],
                 se=total[k],actual_regions=n0,expected=center[k],mean_se=avg[k],mean_regions=n2,
                 scatter=scatter[k],mc_se=scatter[k]/np.sqrt(len(t)),lo=quant[0,k],hi=quant[1,k],
                 adjusted=shock[k],paired_se=paired[k],regions=n1,p=raw[k],holm12=holm(raw)[k],
                 z=zs[k],hits=hit[k],rank=(1+hit[k])/(len(t)+1),joint=(1+count[k])/(len(t)+1)))
    return pd.DataFrame(rows),pd.DataFrame(records)


def validate(y):
    f=y.reshape(y.shape[:-1]+(len(d.FIELDS),len(d.RADII)))
    np.testing.assert_allclose(f[...,0,:]-f[...,1,:],f[...,-1,:],atol=1.e-7,rtol=1.e-6)


def run():
    block,x,y,_=ex.measurements('rotation')
    other,z,r,_=ex.measurements('thin')
    validate(y)
    validate(r)
    np.testing.assert_array_equal(block,other)
    state=solve(x,y)
    ctrl=solve(z,r)
    np.testing.assert_array_equal(np.broadcast_to(x[:,0:1,1,0],z.shape[:2]),z[:,:,0])
    a,c=angle_data(block,state,x)
    trial,b=thinning(block,state,ctrl,z)
    for name,tab in [('angles',a),('contrasts',c),('trials',trial),('thinning',b)]:
        write_csv(d.OUT/f'even_mask_{name}.csv',tab)
    print(c[(c.width==6)&(c.kind=='zero_minus_others')].round(5).to_string(index=False))
    print(b[(b.width==6)].round(5).to_string(index=False))


if __name__=='__main__':
    run()
