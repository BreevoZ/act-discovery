"""Z122. Model misspecification on the actual offset layouts and shifted grids."""
from functools import lru_cache
import numpy as np
from scipy.special import j0
from . import act_filter_robust as q,act_filter_translate_score as t

e,f,a,b=q.e,q.f,q.a,q.b
WIDTH=[.8,.9,.95,.99,1.,1.01,1.05,1.1,1.2,1.4,1.6,2.,3.,4.]
SHIFT=[.05,.1,.2,.3,.4,.5,.6,.75,1.,1.25,1.5]
EDGES=[*np.arange(2000,20001,250),22000,25000]
FILE=a.ROOT/'results'/'act_filter_robust_{}.csv'


def radial(r,L,u=1.,offset=0.,taper=0.,n=104):
    """Circular average over displacement angle in the local tangent plane."""
    x,w=b.nodes(L,taper,n)
    g=w*x*np.exp(-.5*(u*x)**2)*j0(x*offset/a.SIGMA)
    return j0(np.asarray(r)[...,None]/a.SIGMA*x)@g


@lru_cache(maxsize=4)
def family(limit):
    angle=(np.arange(b.ORDER)+.5)*np.pi/b.ORDER
    r=a.CAP*np.cos(angle/2.)
    h=2.*np.cos(np.outer(np.arange(b.ORDER),angle))/b.ORDER
    h[0]/=2.
    # Test more edges than were used to obtain the Bernstein constraints.
    edges=np.unique(np.r_[EDGES,.8*limit,1.1*limit,np.linspace(.8*limit,1.1*limit,25)])
    x={('edge',L):radial(r,L) for L in edges}
    for u in WIDTH:
        x['width',u]=radial(r,limit,u)
    for d in SHIFT:
        x['circle',d]=radial(r,limit,offset=d)
    for roll in [.05,.1,.2,.3,.5,.9]:
        x['roll',roll]=radial(r,limit,taper=roll)
    x['sphere',limit]=b.sphere(r,limit,0.)[:,0]
    # A notch and a high pass break monotonicity or the low-frequency plateau.
    x['notch',.1]=radial(r,limit)-radial(r,.65*limit)+radial(r,.55*limit)
    x['highpass',.6]=radial(r,limit)-radial(r,.6*limit)
    return list(x),h@np.stack(list(x.values()),axis=-1)


def tables(area,layer):
    def load(tag):
        rows=f.pd.read_csv(str(FILE).format(tag))
        return rows[(rows.area==area)&(rows.layer==layer)]
    folds=load('fold')
    main=load('main')
    co=[]
    ratio=[]
    for method in q.METHOD:
        r=folds[folds.method==method].sort_values('fold')
        np.testing.assert_array_equal(r.fold,np.arange(f.FOLDS))
        co.append(np.column_stack([np.ones(len(r)),r[['c0','c1','c2','c3']].values]))
        ratio.append(main.loc[main.method==method,'ratio'].item())
    return np.stack(co,axis=1),np.array(ratio)


def empirical(v,sites,area,layer):
    labels,mat=family(e.STAR[layer])
    weights,power=tables(area,layer)
    fold=v.fold()
    idx=np.nonzero(v.test)[0]
    test=sites.obs[v.test[sites.mask]]
    omega=1./(len(v.ra)*v.test.sum(axis=1)[idx])
    co=weights[fold[idx]]
    signal=e.contrasts(v.x,v.d[:,:,1])[v.test]
    out=np.einsum('ni,nmi->nm',signal,co)
    ref_power=omega@signal[:,0]**2
    np.testing.assert_allclose((omega@out**2)/ref_power,power,rtol=2.e-10)
    ref=test[:,0]@mat
    refmean=omega@ref
    if abs(ref).min()<1.e-13 or abs(refmean).min()<1.e-13:
        raise ArithmeticError('reference')
    rows=[]
    L=e.STAR[layer]
    for j,method in enumerate(q.METHOD):
        response=np.einsum('nik,ni->nk',test,co[:,j])@mat
        mean=omega@response
        rel=response/ref
        worst=abs(rel-1.).max(axis=0)
        for i,(case,value) in enumerate(labels):
            inside=int((case=='edge' and .8*L<=value<=1.1*L) or (case=='width' and value==1.)
                       or (case=='roll' and value<=.2))
            if method!='free' and inside and worst[i]>e.TARGET:
                raise ArithmeticError('excess loss')
            rows.append(dict(area=area,layer=layer,method=method,case=case,value=value,inside=inside,
                response=mean[i],reference=refmean[i],refmin=ref[:,i].min(),minimum=rel[:,i].min(),maximum=rel[:,i].max(),
                relative=mean[i]/refmean[i],worst=worst[i],failure=omega@(abs(rel[:,i]-1.)>e.TARGET),
                negative=omega@(rel[:,i]<0.),power=power[j],
                ratio=power[j]*(refmean[i]/mean[i])**2,sensitivity=mean[i]/(refmean[i]*np.sqrt(power[j]))))
    return rows

def translate(trial,area):
    """Transfer fixed Z122 fits to new grids, without refitting on the subset."""
    v,raw,slope=trial
    co,_=tables(area,t.t.SOURCE)
    idx=np.nonzero(v.test)[0]
    omega=1./(len(v.ra)*v.test.sum(axis=1)[idx])
    w=co[v.fold()[idx]]
    disk=np.zeros((len(w),1,5))
    disk[:,:,0]=1.
    w=np.concatenate([w,disk],axis=1)
    r=raw[:,:,:5,:]
    A=raw[:,:,5,:]
    h=np.stack([A,r[:,:,0,:]+slope[:,:,None]*r[:,:,1,:]-A,*np.moveaxis(r[:,:,2:],2,0)],axis=2)
    phi=w@h[:,:,:,2].swapaxes(1,2)
    ref=phi[:,-1,:]
    rows=[]
    for tap,code in enumerate([16,12]):
        y=w@h[:,:,:,tap].swapaxes(1,2)
        z=y[:,:,:-1]
        avg=z.mean(axis=2)
        power=np.einsum('i,ijk->j',omega,z**2)/z.shape[-1]
        var=omega@((z-avg[:,:,None])**2).mean(axis=2)
        fraction=var/power
        np.testing.assert_allclose(var,power-omega@(avg**2),atol=2.e-11,rtol=0.)
        change=abs(phi/ref[:,None]-1.)
        for j,name in enumerate(q.METHOD+['disk']):
            rows.append(dict(area=area,method=name,taps=code,n=len(v.ra),sites=len(idx),
              power=power[j],fraction=fraction[j],variance=var[j],native=omega@(y[:,j,-1]**2),
              phase_loss=change[:,j,:-1].max(),native_loss=change[:,j,-1].max(),
              fail=omega@((change[:,j,:-1]>e.TARGET).mean(axis=1)),
              mean=omega@phi[:,j,:-1].mean(axis=1),reference=omega@ref[:,:-1].mean(axis=1)))
    return rows


def run():
    data=a.collect()
    rows=[]
    for area in f.AREAS:
        sites=e.geometry(data,area)
        for j,layer in enumerate(a.MAPS):
            v=f.panel(data,area,j)
            np.testing.assert_array_equal(sites.mask,v.test|v.fit)
            rows+=empirical(v,sites,area,layer)
    tab=f.pd.DataFrame(rows)
    show=tab[(tab.method=='robust')&(tab.case=='width')&(tab.value.isin([1.,1.2,2.]))]
    print(show.round(5).to_string(index=False),flush=True)
    trials,_=t.t.collect()
    translated=[row for area,trial in zip(f.AREAS,trials,strict=True) for row in translate(trial,area)]
    a.write('robust_signal',tab)
    a.write('robust_phase',translated)


if __name__=='__main__':
    run()
