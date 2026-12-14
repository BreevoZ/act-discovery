"""Z48. Transport the control offsets before testing true coordinate phases."""
import numpy as np
from . import radio_external_stats as a, registration_mode as mode

r,p,rp,s=a.r,a.p,a.rp,a.s


def transport(t,z,q,model='both'):
    ra,dec=r.locations(t,model)
    u,v=mode.observation(t,z)
    k=z['center']
    vec=q['west']+1j*q['north']
    x,y=p.geo.destination(ra[k],dec[k],abs(vec)/60.,np.angle(vec))
    on=z['slot']==0
    if np.max(60.*abs(p.geo.vector(x[on],y[on],u[on],v[on])))>1.e-6:
        raise ArithmeticError('transport')
    x[on]=u[on]
    y[on]=v[on]
    return ra,dec,x,y,u,v


def combine(t,q,pos,period=3.,extent=60.,square=False,actual=False,split='all'):
    ra,dec,x,y,u,v=pos
    k=q['center']
    which=q['slot']==0
    if square:
        if extent*np.sqrt(2.)+22.>p.LIMIT:
            raise ValueError('incomplete square')
        dx=3600.*((ra[k]-x+180.)%360.-180.)
        dy=3600.*(y-dec[k])
        keep=(abs(dx)<=extent)&(abs(dy)<=extent)
    else:
        if extent+22.>p.LIMIT:
            raise ValueError('incomplete cap')
        keep=np.hypot(q['west'],q['north'])<=extent
    if split=='compact':
        keep&=q['compact']>0.
    elif split=='bright':
        keep&=q['flux']>=20.
    elif split=='faint':
        keep&=q['flux']<20.
    elif split!='all':
        raise ValueError(split)
    w_on=keep*which
    w_off=keep*~which/p.NCTRL
    w=w_on-w_off
    anchor=a.harmonic(ra,dec,period)[k]
    h=a.harmonic(u,v,period) if actual else a.harmonic(x,y,period)
    sx,sy=a.orient(t.ra.values,t.dec.values)
    score=a.values(h,sx[k],sy[k])
    residual=h*anchor.conj()
    components=np.column_stack([h,anchor,residual])
    v=a.totals(k,np.column_stack([w_on,w_off,w[:,None]*score,
          w[:,None]*components.real,w[:,None]*components.imag,
          w_on*score[:,0],w_off*score[:,0]]),len(t))
    return v


def independent(sums):
    """Compare E[exp(i angle)] to a within-band product of first harmonics."""
    n=sums[...,0]-sums[...,1]
    if np.any(n<=0.):
        raise ArithmeticError('weak stratum')
    j=2+len(a.STAT)
    c=sums[...,j:j+6]+1j*sums[...,j+6:j+12]
    v,x,e=c[...,:2],c[...,2:4],c[...,4:6]
    expected=(x*e/n[...,None]).sum(axis=-2)/n.sum(axis=-1)[...,None]
    actual=v.sum(axis=-2)/n.sum(axis=-1)[...,None]
    origin=x.sum(axis=-2)/n.sum(axis=-1)[...,None]
    cols=[np.column_stack([z.real,z.real.mean(axis=-1)]) for z in (origin,actual,expected,actual-expected)]
    return np.stack(cols,axis=1)


def product(out,t,d,key,sky,pitch=10.):
    b,j=np.unique(sky,return_inverse=True)
    band,h=np.unique(np.floor(t.dec.values/pitch) if pitch<180. else np.zeros(len(t)),return_inverse=True)
    raw=np.zeros((len(b),len(band),d.shape[1]))
    np.add.at(raw,(j,h),d)
    v=np.concatenate([raw.sum(axis=0)[None],raw.sum(axis=0)-raw])
    pos=np.min(v[...,0]-v[...,1])
    if pos<=0:
        out['external_model'].append(dict(**key,pitch=pitch,valid=0,minimum=pos))
        return
    model=independent(v)
    se=s.lm.jack(model)
    for k,axis in enumerate(['x','y','both']):
        row=dict(**key,pitch=pitch,axis=axis,valid=1,minimum=pos)
        for i,name in enumerate(['center','external','independent','residual']):
            row[name]=model[0,i,k]
            row[name+'_se']=se[i,k]
        out['external_model'].append(row)


def add(out,t,tag,case,data,where,width=6.,offset=0.,primary=False,compare=False):
    d=data[where]
    sub=t[where]
    sky=a.sky_blocks(sub.ra.values,sub.dec.values,width,offset)
    key=dict(tag=tag,method='single',case=case,width=width,offset=offset)
    a.measure(out,key,sky,d[:,0],d[:,1],d[:,2:2+len(a.STAT)],main=primary)
    _,by=a.grouped(sky,np.column_stack([d[:,-2:],d[:,0]-d[:,1]]))
    means,err,_=a.ratio(by[:,:2],by[:,2])
    out['external_window'].append(dict(**key,contribution_on=means[0],contribution_off=means[1],
                                      on_se=err[0],off_se=err[1]))
    if compare:
        for pitch in [10.,180.]:
            product(out,sub,d,key,sky,pitch)


def analysis(out,tag):
    if tag=='xray':
        t,_=p.sample()
        raw=p.data(t)
        q=dict(r.project(t,raw,'both'))
        native=r.project(t,raw,'native')
    else:
        t=rp.targets(tag)
        raw=rp.data(t,tag)
        q=s.project(t,raw)
        native=s.project(t,raw,'native')
    pos=transport(t,raw,q)
    sub=t['mask'].values=='S'
    single=sub&(t.group.values=='single')
    adjacent=sub&t.group.isin(['horizontal','vertical']).values
    allsimple=single|adjacent|(sub&t.group.isin(['diagonal','corner']).values)
    data=combine(t,q,pos)
    add(out,t,tag,'main',data,single,primary=tag!='xray',compare=True)
    for w,o in [(6.,3.),(12.,0.),(18.,9.)]:
        add(out,t,tag,'grid',data,single,w,o)
    for name,where in [('adjacent',adjacent),('simple',allsimple),('I',(~sub)&(t.group.values=='single'))]:
        add(out,t,tag,name,data,where,compare=True)
    for name,opts in [('small',dict(extent=40.)),('large',dict(extent=90.)),
          ('square',dict(extent=45.,square=True)),('sky_control',dict(actual=True)),
          ('two',dict(period=2.)),('four',dict(period=4.)),('five',dict(period=5.))]:
        add(out,t,tag,name,combine(t,q,pos,**opts),single,compare=name in ('small','large','square'))
    add(out,t,tag,'native',combine(t,native,transport(t,raw,native,'native')),single)
    if tag!='xray':
        for key in ['faint','bright','compact']:
            add(out,t,tag,key,combine(t,q,pos,split=key),single,compare=True)
