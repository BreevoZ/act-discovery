"""Z118. Correct the Z117 power ratio for finite angular support and refit deletions."""
import numpy as np
from . import act_filter as f,act_filter_band_kernel as b

a=b.a
K=a.K
SELECT=[0,1,2,3,4,K+1]
F=f.FOLDS
P=b.ORDER
H=2*K+1


def geometry(data,area):
    """Native held-out kernels, compressed on the injection basis in memory."""
    w,t,g,rec=data
    use=g.copy()
    use[:,4:]=False
    use&=a.sample.sky(w,area)[:,None]
    source,slot=np.nonzero(use)
    ra,dec=a.z.directions(w)
    ra,dec=ra[source,slot+1],dec[source,slot+1]
    slope=rec['slope'][use[g],1]
    obs=np.empty((len(ra),K+1,P))
    for start in range(0,len(ra),192):
        i=slice(start,start+192)
        _,_,r,area_pix=a.layout(ra[i],dec[i])
        dual,_,d,*_=a.kernels(r,area_pix)
        np.testing.assert_allclose(d[:,1],slope[i],atol=1.e-13,rtol=0.)
        obs[i]=b.moments(dual[:,SELECT],r)
    return use[use.any(axis=1)],obs


def compressed(v,obs):
    """Source moments for the responses of A[:,0]+d*A[:,1] and the disk."""
    row=np.nonzero(v.test)[0]
    slope=v.d[v.test][:,1]
    z=np.concatenate([obs[:,:K],obs[:,:K]*slope[:,None,None],obs[:,K:]],axis=1)
    sums=f.rowsum(z.reshape(len(row),-1),row,len(v.ra))
    return sums/v.test.sum(axis=1,keepdims=True)


def fit(q,rep):
    power,_,basis,_=f.powers(q[:,:,:f.P])
    n=q[:,:,0].sum(axis=1)
    feature=q[:,:,f.P:].reshape(len(q),F,H,P)
    weights=basis.swapaxes(-2,-1).reshape(len(q),F,2*K)
    response=np.einsum('nfk,nfkp->np',weights,feature[:,:,:2*K].astype(float))
    measured=response@rep/n[:,None]
    old=feature[:,:,-1].sum(axis=1).astype(float)@rep/n[:,None]
    value,ref=measured[:,::2],old[:,::2]
    ratio=(power[:,f.J]/power[:,1])[:,None]
    loss=ratio*(ref/value)**2
    if not np.isfinite(loss).all() or (loss<=0.).any():
        raise ValueError('zero response in band model')
    return dict(log=np.log(loss),measured=value,aperture=ref,
        deriv=measured[:,1::2],ap_deriv=old[:,1::2],ratio=ratio,basis=basis,power=power)


def local(v,obs,rep,result):
    """Check all site responses explicitly and compare individual normalizations."""
    fold=v.fold()
    basis=result['basis'][0,fold]
    i=np.nonzero(v.test)[0]
    d=v.d[v.test][:,1:2]
    w=basis[i,:,0]+d*basis[i,:,1]
    omega=1./(len(v.ra)*v.test.sum(axis=1)[i])
    z=v.x[v.test]
    out={}
    for name,m,sig in [('measured',np.einsum('nk,nkp->np',w,obs[:,:K]),(w*z[:,:K]).sum(axis=1)),
                        ('aperture',obs[:,K],z[:,K+1])]:
        x=m@rep[:,::2]
        mean=omega@x
        np.testing.assert_allclose(mean,result[name][0],atol=8.e-12)
        ref_power=result['power'][0,f.J if name=='measured' else 1]
        np.testing.assert_allclose(omega@(sig*sig),ref_power,rtol=2.e-10)
        out[name]=dict(sd=np.sqrt(omega@(x-mean)**2),negative=omega@(x<0.),
                       min=x.min(axis=0),max=x.max(axis=0),
                       small=omega@(abs(x)<.01),individual=omega@(sig[:,None]/x)**2)
    return out


def jack(tab,q,fold,lab,rep):
    ids,j=np.unique(lab,return_inverse=True)
    blocks=f.rowsum(tab,j*F+fold,len(ids)*F).reshape(len(ids),F,-1)
    trial=fit(q[None]-blocks,rep)
    return ids,blocks[:,:,0].sum(axis=1),trial


def analyze(v,area,layer,obs,rep):
    fold=v.fold()
    tab=np.column_stack([f.sufficient(v),compressed(v,obs)])
    q=f.rowsum(tab,fold,F)
    res=fit(q[None],rep)
    data=local(v,obs,rep,res)
    idx=b.GRID.index((4000 if layer=='triple' else 17000,0.))
    point=res['log'][0]
    np.testing.assert_allclose(res['measured'][0,-1],1.,atol=1.e-11,rtol=0.)
    np.testing.assert_allclose(res['aperture'][0,-1],1.,atol=1.e-11,rtol=0.)
    np.testing.assert_allclose(res['deriv'][0,-1],res['ap_deriv'][0,-1],atol=1.e-11)
    info=dict(area=area,layer=layer,n=len(v.ra))
    stats=[]
    deletion=[]
    for width,phase in f.s.GRID:
        reg=f.s.s.region(v.ra,width,phase)
        ids,lost,trial=jack(tab,q,fold,reg,rep)
        df=len(ids)-1
        sd=trial['log'].std(axis=0)*np.sqrt(df)
        span=f.t.isf(.00625,df)*sd
        stats.append([point-span,point+span,sd,trial['measured'].min(axis=0),
                      trial['aperture'].min(axis=0),trial['log'].min(axis=0),
                      trial['log'].max(axis=0)])
        for j,key in enumerate(ids):
            deletion.append(dict(**info,width=width,phase=phase,block=key,lost=lost[j],
                limit=b.GRID[idx][0],ratio=np.exp(trial['log'][j,idx]),
                response=trial['measured'][j,idx],reference=trial['aperture'][j,idx]))
    stats=np.array(stats)
    out=[]
    for i,(limit,roll) in enumerate(b.GRID):
        r,p=res['measured'][0,i],res['aperture'][0,i]
        dr,dp=res['deriv'][0,i],res['ap_deriv'][0,i]
        h=stats[:,:,i]
        # Preserve extreme and negative values instead of taking abs(response).
        positive=min(r,p,h[:,3].min(),h[:,4].min())>0.
        low,high=np.exp([h[:,0].min(),h[:,1].max()])
        u,t=data['measured'],data['aperture']
        row=dict(**info,limit=limit,roll=roll,primary=int(i==idx and layer in a.MAPS[:2]),
           ratio=np.exp(point[i]),low=low,high=high,positive=int(positive),unscaled=res['ratio'][0,0],
           response=r,reference=p,slope=dr/r,ref_slope=dp/p,sd_log=h[:,2].max(),
           min_delete=np.exp(h[:,5].min()),max_delete=np.exp(h[:,6].max()),
           site_ratio=u['individual'][i]/t['individual'][i],
           **{tag+k:z[k][i] for tag,z in [('site_',u),('ref_',t)]
              for k in ['sd','negative','min','max','small']})
        out.append(row)
    print(area,layer,[(x['limit'],x['roll'],round(x['response'],5),
             round(x['reference'],5),round(x['ratio'],5)) for x in out
             if (x['limit'],x['roll']) in b.TOP],flush=True)
    return out,deletion


def run():
    data=a.collect()
    rep=b.representation()
    rows,deleted=[],[]
    for area in f.AREAS:
        use,obs=geometry(data,area)
        for j,layer in enumerate(a.MAPS):
            v=f.panel(data,area,j)
            np.testing.assert_array_equal(v.test,use)
            q,z=analyze(v,area,layer,obs,rep)
            rows+=q
            deleted+=z
    tab=f.pd.DataFrame(rows)
    if tab.primary.sum()!=4:
        raise ValueError('primary count')
    print(tab[tab.primary==1].round(6).to_string(index=False))
    a.write('band_main',rows)
    a.write('band_delete',deleted)


if __name__=='__main__':
    run()
