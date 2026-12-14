"""Z45e. Counterpart phases on the native ACT grid, independent of source class."""
import numpy as np
import pandas as pd
from . import registration_mode as f,astrometry_stats as m

p,r=m.p,f.r
NAMES=['fields','on','off','net','cw','cn','sw','sn','difference','imag']
GROUPS=['single','horizontal','vertical','match_h','match_v']
CONTRAST=['horizontal','vertical','both','sine','mean_on_axis','mean_cross_axis']


def measure(u,v,cx,cy,center,slot,n,half=60.,freq=1.,weight=None):
    """Square in RA coordinate and Dec, with sky-fixed angular phases."""
    if half>60. or half<=0.:
        raise ValueError('extent')
    w=((cx-u+180.)%360.-180.)*3600.
    y=(v-cy)*3600.
    include=(abs(w)<=half)&(abs(y)<=half)
    index=center[include]
    def count(value):
        return np.bincount(index,weights=value,minlength=n)
    on=(slot[include]==0).astype(float)
    off=(1.-on)/p.NCTRL
    if weight is not None:
        on*=weight[include]
        off*=weight[include]
    amount=on-off
    a=(-u[include]*120.)*(freq*2.*np.pi)
    b=(v[include]*120.)*(freq*2.*np.pi)
    return np.column_stack([np.ones(n),count(on),count(off),count(amount),
          count(amount*np.cos(a)),count(amount*np.cos(b)),count(amount*np.sin(a)),count(amount*np.sin(b))])


def coordinates(t,z):
    a,b=p.positions(*r.locations(t,'both'))
    ra,dec=p.positions(t.ra.values,t.dec.values)
    move=np.max(60.*abs(p.geo.vector(ra,dec,a,b)))
    if move+60.*np.sqrt(2.)>p.LIMIT:
        raise ValueError('incomplete phase aperture')
    u,v=f.observation(t,z)
    k=z['center'],z['slot']
    return u,v,a[k],b[k],*k,len(t)


def normalize(x):
    a,b,c,d,e,f0,g,h=np.moveaxis(x,-1,0)
    safe=np.where(d>0,d,np.nan)
    return np.stack([a,b,c,d,e/safe,f0/safe,g/safe,h/safe,(e-f0)/safe,(g-h)/safe],axis=-1)


def estimator(s):
    total=[s[...,j,:,:].sum(axis=-2) for j in range(3)]
    for k in [1,2]:
        n=s[...,0,:,0]
        b=s[...,k,:,0]
        ratio=np.where(b==0,0.,b/np.where(n>0,n,np.nan))
        total.append((ratio[...,None]*s[...,0,:,:]).sum(axis=-2))
    y=normalize(np.stack(total,axis=-2))
    h=y[...,1,:]-y[...,3,:]
    v=y[...,2,:]-y[...,4,:]
    ans=np.stack([h[...,8],-v[...,8],(h[...,8]-v[...,8])*.5,
           (h[...,9]-v[...,9])*.5,.5*(h[...,4]+v[...,5]),.5*(h[...,5]+v[...,4])],axis=-1)
    return y,ans


def report(t,values,mask,sample,test,out,width=6.,offset=0.,strata=10.,full=False):
    a,b,lat,drop=m.reduce(t,values,mask,width,offset,strata)
    tot=a.sum(axis=0)
    groups,estimate=estimator(tot)
    loo,h=estimator(tot-a)
    for j,name in enumerate(GROUPS):
        status=np.isfinite(loo[:,j]).all()
        out['phase_groups'].append(dict(sample=sample,test=test,group=name,blocks=len(a),
               **dict(zip(NAMES,groups[j])),stable=int(status)))
    if full:
        for name in ['diagonal','corner','inpaint']:
            use=(t['mask'].values=='I')&(t.group.values=='single') if name=='inpaint' else t.group.values==name
            if np.any(use&mask):
                out['phase_groups'].append(dict(sample=sample,test=test,group=name,blocks=len(a),
                  **dict(zip(NAMES,normalize(values[mask&use].sum(axis=0)))),stable=-1))
        for k,s in enumerate(lat):
            group,contrast=estimator(tot[:,k:k+1])
            out['phase_detail'].append(dict(sample=sample,low=10.*s,raw=contrast[2],
                      h=group[1,8],v=group[2,8],single=group[0,8],
                      hits_h=group[1,3],hits_v=group[2,3]))
    if not np.isfinite(h).all() or not np.isfinite(estimate).all():
        return
    se=m.jack(estimate,h)
    for j,name in enumerate(CONTRAST):
        out['phase'].append(dict(sample=sample,test=test,statistic=name,blocks=len(a),drop=drop,
                    value=estimate[j],se=se[j],loo_min=h[:,j].min(),loo_max=h[:,j].max()))
    if full:
        rng=np.random.default_rng(573569)
        sims=[]
        for size in (1000,)*9+(999,):
            weights=rng.multinomial(len(a),np.full(len(a),1./len(a)),size=size)
            res=(weights@a.reshape(len(a),-1)).reshape((size,)+tot.shape)
            sims.append(estimator(res)[1][:,2])
        d=np.concatenate(sims)
        valid=d[np.isfinite(d)]
        low,high=np.percentile(valid,[2.5,97.5])
        out['phase_test'].append(dict(sample=sample,estimate=estimate[2],se=se[2],draws=len(d),
           valid=len(valid),low=low,high=high,signs=99999,p=m.sign_test(estimate[2],h[:,2])))


def run():
    out={k:[] for k in ['phase','phase_test','phase_detail','phase_groups']}
    for key in ['corrected','raw','lrg','elg']:
        if key in ['corrected','raw']:
            t,_=p.sample()
            z=p.data(t,key)
            cases=[(key,np.ones(len(t),bool))]
        else:
            t=r.optical_targets()
            z=r.data(t,key)
            cases=[(key+'_east',~t.west.values),(key+'_west',t.west.values)]
        inputs=coordinates(t,z)
        main=measure(*inputs)
        for name,where in cases:
            report(t,main,where,name,'main',out,full=True)
            if key!='corrected':
                continue
            for rad in [30.,45.]:
                report(t,measure(*inputs,half=rad),where,name,'width'+str(int(rad)),out)
            for freq in [.5,2.,3.]:
                report(t,measure(*inputs,freq=freq),where,name,'harmonic'+str(freq),out)
            bright=(z['cts']>=20.).astype(float)
            for tag,w in [('faint',1.-bright),('bright',bright)]:
                report(t,measure(*inputs,weight=w),where,name,tag,out)
            for tag,s in [('l',t.lon.values>270.),('b',t.lat.values>0.),('dec',t.dec.values>-30.)]:
                report(t,main,s,name,tag+'_high',out)
                report(t,main,~s,name,tag+'_low',out)
            for u,o in [(6.,3.),(12.,0.),(18.,9.)]:
                report(t,main,where,name,'grid'+str(int(u)),out,width=u,offset=o)
            report(t,main,where,name,'fine',out,strata=5.)
    for name,rows in out.items():
        p.write(name,pd.DataFrame(rows))
    print(pd.DataFrame(out['phase_test']).to_string(index=False))


if __name__=='__main__':
    run()
