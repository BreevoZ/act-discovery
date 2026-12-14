"""Z45b. Physical registration checks. Geometric disk centers are unchanged."""
import numpy as np
import pandas as pd
from . import registration as r,registration_mode as f,astrometry_stats as m

p=r.p
SAMPLE=['single','horizontal','vertical','diagonal','corner']


def groups(t,include_i=False):
    s=t['mask'].values=='S'
    a=t.group.values
    main=s&np.isin(a,p.c.AXES)
    ret={'main':main,'axes':main&(a!='single')}
    ret.update({key:s&(a==key) for key in SAMPLE})
    if include_i:
        ret['inpaint']=(~s)&(a=='single')
    return ret


def moment(tab,out,kind,name,model,radius,threshold,labels,extra):
    """Jointly recompute the excess mean and second moments by deleting regions."""
    u=labels[name]
    b,j=np.unique(m.sky_blocks(tab.ra.values[u],tab.dec.values[u]),return_inverse=True)
    h=np.zeros((len(b),extra.shape[1]))
    np.add.at(h,j,extra[u])
    total=h.sum(axis=0)
    value=m.scale(total)
    loo=m.scale(total-h)
    if not (np.isfinite(loo).all() and np.isfinite(value).all()):
        return
    se=m.jack(value,loo)
    out['residual'].append(dict(mode=kind,group=name,model=model,radius=radius,threshold=threshold,
            blocks=len(b),**dict(zip(m.MOMENT,value)),
            **dict(zip([k+'_se' for k in m.MOMENT],se))))


def direction(t,z,out,mode,model,radius,threshold):
    y=m.moments(z,len(t),radius=radius,threshold=threshold)
    a,b,_,drop=m.reduce(t,y,np.ones(len(t),bool))
    assert not drop
    q=a.sum(axis=0)
    u,theta=m.estimate(q)
    _,loo=m.estimate(q-a)
    error=m.jack(theta,loo)
    for k,name in enumerate(m.TARGET):
        out['shift_direction'].append(dict(mode=mode,model=model,radius=radius,threshold=threshold,
         statistic=name,value=theta[k],se=error[k],loo_min=loo[:,k].min(),loo_max=loo[:,k].max()))


def xray(out):
    t,_=p.sample()
    blocks=m.sky_blocks(t.ra.values,t.dec.values)
    labels=groups(t,True)
    for s in [-60,-50,-40,-30,-20,-10,0,10]:
        labels['lat'+str(s)]=labels['main']&(np.floor(t.dec.values/10.)*10.==s)
    for kind in ['corrected','raw']:
        z=p.data(t,kind)
        for model in r.MODELS:
            h=r.project(t,z,model)
            a=m.moments(h,len(t))
            if model=='native':
                np.testing.assert_allclose(h['west'],z['west'],rtol=0.,atol=2.e-8)
                np.testing.assert_allclose(h['north'],z['north'],rtol=0.,atol=2.e-8)
            if model in ['native','both']:
                for u in labels:
                    moment(t,out,kind,u,model,40.,0.,labels,a)
            else:
                for u in ['main','inpaint']:
                    moment(t,out,kind,u,model,40.,0.,labels,a)
            for u in ['main','single','horizontal','vertical','inpaint']:
                mask=labels[u]
                score=r.score(h,len(t))[mask]
                _,code=np.unique(blocks[mask],return_inverse=True)
                y=np.column_stack([np.ones(len(score)),score])
                acc=np.zeros((code.max()+1,4))
                np.add.at(acc,code,y)
                tot=acc.sum(axis=0)
                val=tot[1:]/tot[0]
                leave=tot-acc
                se=m.jack(val,leave[:,1:]/leave[:,:1])
                out['xray_score'].append(dict(mode=kind,group=u,model=model,score=val[0],
                        se=se[0],on=val[1],chance=val[2]))
            if model!='both':
                continue
            for rad,lower in [(20.,0.),(30.,0.),(40.,0.),(50.,0.),(60.,0.),
                              (40.,10.),(40.,20.),(40.,40.)]:
                direction(t,h,out,kind,model,rad,lower)
                if rad==40. and lower==0.:
                    continue
                a=m.moments(h,len(t),radius=rad,threshold=lower)
                for u in ['main','single','horizontal','vertical','inpaint']:
                    moment(t,out,kind,u,model,rad,lower,labels,a)
        for u in ['main','single','axes','horizontal','vertical','diagonal','inpaint']:
            for sigma,threshold in [(14.,0.),(14.,20.),(10.,0.),(18.,0.)]:
                row=f.fit(t,z,labels[u],blocks,sigma,threshold)
                out['mode'].append(dict(tracer='xray_'+kind,area='west',group=u,
                            sigma=sigma,threshold=threshold,**row))
        if kind=='corrected':
            for u in labels:
                if u.startswith('lat'):
                    row=f.fit(t,z,labels[u],blocks)
                    out['mode'].append(dict(tracer='xray_'+kind,area='west',group=u,
                            sigma=14.,threshold=0.,**row))
        print(kind,'registered',flush=True)


def optical(out):
    t=r.optical_targets()
    z=r.data(t,'lrg')
    labels=groups(t)
    blocks=m.sky_blocks(t.ra.values,t.dec.values)
    for region in ['east','west']:
        v=t.west.values==(region=='west')
        for u in ['main','single','axes']:
            for sigma in [14.,10.,18.]:
                row=f.fit(t,z,labels[u]&v,blocks,sigma)
                out['mode'].append(dict(tracer='lrg',area=region,group=u,sigma=sigma,threshold=0.,**row))


def run():
    out={k:[] for k in ['residual','mode','xray_score','shift_direction']}
    xray(out)
    optical(out)
    modes=pd.DataFrame(out['mode'])
    print(modes[(modes.sigma==14.)&(modes.threshold==0.)&
               modes.group.isin(['main','inpaint'])].to_string(index=False))
    for name,data in out.items():
        p.write(name,pd.DataFrame(data))


if __name__=='__main__':
    run()
