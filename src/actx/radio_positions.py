"""Z47. Independent positional predictions, phase and signed migration test."""
import numpy as np
import pandas as pd
from . import radio_stats as s, registration_transfer as tr, registration_mode as mode
from . import registration_phase as ph

p,r,rp,st=s.p,s.r,s.rp,s.st
lm=s.lm
NAMES=['x0','x1','x2','y0','y1','y2','dx','dy','both','cross_x','cross_y','cross_both']


def differences(t,q,radius=40.,take=None,axis=True):
    """Coordinate arcsec inside a *spherical* on or control aperture."""
    if not 0.<radius<=r.RF:
        raise ValueError('aperture')
    a,d=p.positions(*r.locations(t,'both'))
    ix=q['center'],q['slot']
    if axis:
        w=((a[ix]-q['ra']+180.)%360.-180.)*3600.
        n=(q['dec']-d[ix])*3600.
    else:
        w=q['west']/np.cos(np.deg2rad(d[ix]))
        n=q['north']
    use=np.hypot(q['west'],q['north'])<=radius
    if take is not None:
        use&=take
    mult=use*np.where(q['slot']==0,1.,-1./p.NCTRL)
    return np.stack([np.bincount(ix[0],weights=mult*v,minlength=len(t)) for v in (1.,w,n)],axis=1)


def sums(t,data,width=6.,offset=0.):
    """In the aligned frame class zero indicates the preferred residue."""
    b,i=np.unique(st.sky_blocks(t.ra.values,t.dec.values,width,offset),return_inverse=True)
    x,y=lm.mix.labels(t)
    ax,ay=lm.mix.lc.orient(t.ra.values,t.dec.values)
    v=data*np.column_stack([np.ones(len(t)),ax,ay])
    out=np.zeros((len(b),2,3,3))
    for j,key in enumerate([x,y]):
        np.add.at(out[:,j],(i,key.astype(int)),v)
    return out


def migration(v):
    n=v[...,0]
    if (n<=0).any():
        raise ValueError('empty class')
    mark=v[...,1:]/n[...,None]
    w=mark[...,0,:,0]
    z=mark[...,1,:,1]
    delta=lambda y:y[...,0]-y[...,2]
    dx,dy=delta(w),delta(z)
    a,b=delta(mark[...,0,:,1]),delta(mark[...,1,:,0])
    return np.concatenate([w,z,np.stack([dx,dy,.5*(dx+dy),a,b,.5*(a+b)],axis=-1)],axis=-1)


def test(out,t,v,tag,case='main',width=6.,offset=0.):
    a=sums(t,v,width,offset)
    all=a.sum(axis=0)
    z=migration(all)
    omit=migration(all-a)
    se=ph.m.jack(z,omit)
    use=case=='main'
    if use:
        rng=np.random.default_rng(56042)
        b=len(a)
        w=rng.multinomial(b,np.full(b,1./b),size=9999)
        d=migration((w@a.reshape(b,-1)).reshape(len(w),2,3,3))
    for k,key in enumerate(NAMES):
        row=dict(tag=tag,case=case,fields=len(t),blocks=len(a),width=width,offset=offset,
               statistic=key,excess=all[0,:,0].sum(),value=z[k],se=se[k],
               min_delete=omit[:,k].min(),max_delete=omit[:,k].max())
        if use:
            low,high=np.percentile(d[:,k],[2.5,97.5])
            row.update(draws=len(d),lo95=low,hi95=high)
        out['migration'].append(row)


def positions(out,t,z,tag,keep):
    sky=st.sky_blocks(t.ra.values,t.dec.values)
    single=keep&(t.group.values=='single')
    class_a=np.zeros(len(t),bool)
    class_a[single]=s.a.assignment(t.x.values[single],t.y.values[single])
    tests=dict(main=keep,single=single,A=single&class_a,B=single&~class_a,axes=keep&~single,
               I=t['mask'].values=='I',south=keep&(t.dec.values< -30.),north=keep&(t.dec.values>= -30.))
    for low in range(-60,21,10):
        tests['band'+str(low)]=keep&(t.dec.values>=low)&(t.dec.values<low+10.)
    score0=r.score(s.project(t,z,'native'),len(t))
    score1=r.score(s.project(t,z),len(t))
    for key,k in tests.items():
        if k.sum()<100 or np.unique(sky[k]).size<5:
            continue
        fit=mode.fit(t,z,k,sky)
        _,n,v=st.counts(sky[k],np.column_stack([score0[k,0],score1[k,0],score1[k]-score0[k]]))
        mean,se,loo=st.summarize(n,v)
        out['position'].append(dict(tag=tag,group=key,**fit,native=mean[0],half=mean[1],
                 gain=mean[2],gain_se=se[2],control=mean[4],control_se=se[4]))
    values,b,ok=tr.apply(t,z,tr.read())
    for key in ['main','single','axes','I']:
        tr.summarize(t,values,b,ok,tests[key],tag+'_'+key,out)


def run():
    out={k:[] for k in ['migration','position','transfer','transfer_bins','transfer_test',
                        'phase','phase_detail','phase_test','phase_groups']}
    for tag in rp.TAGS:
        t=rp.targets(tag)
        z=rp.data(t,tag)
        keep=(t['mask'].values=='S')&t.group.isin(p.c.AXES).values
        single=keep&(t.group.values=='single')
        q=s.project(t,z)
        v=differences(t,q)
        test(out,t[single],v[single],tag)
        for w,o in [(6.,3.),(12.,0.),(18.,9.)]:
            test(out,t[single],v[single],tag,'grid',w,o)
        for name,opts in [('small',dict(radius=25.)),('large',dict(radius=60.)),('tangent',dict(axis=False)),
                   ('bright',dict(take=q['flux']>=20.)),('faint',dict(take=q['flux']<20.)),
                   ('compact',dict(take=q['compact']>0.))]:
            test(out,t[single],differences(t,q,**opts)[single],tag,name)
        inputs=ph.coordinates(t,z)
        for name,opts in [('main',{}),('narrow',dict(half=30.)),('second',dict(freq=2.)),
             ('compact',dict(weight=q['compact'])),('bright',dict(weight=(q['flux']>=20.).astype(float)))]:
            ph.report(t,ph.measure(*inputs,**opts),np.ones(len(t),bool),tag,name,out,full=name=='main')
        positions(out,t,z,tag,keep)
    for key,rows in out.items():
        rp.write(key,rows)
    print(pd.DataFrame(out['phase_test']).to_string(index=False))
    tab=pd.DataFrame(out['migration'])
    print(tab[(tab.case=='main')&tab.statistic.isin(['dx','dy','both','cross_both'])].to_string(index=False))


if __name__=='__main__':
    run()
