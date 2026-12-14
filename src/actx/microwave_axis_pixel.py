"""Z57. Exterior dipoles of A holes with one variable coordinate."""
from pathlib import Path
from contextlib import ExitStack
import numpy as np
from astropy.coordinates import SkyCoord
from . import microwave_exterior_pixel as e
from .compact import signature

p,a,m,rs=e.p,e.a,e.m,e.rs
q=p.q
BASE=m.BASE/'axis'
N=4
TOL=1.e-9


def common(col,row):
    both=np.stack([a.offsets(col),a.offsets(row)],axis=1)
    if not np.all(abs(both).sum(axis=1)==1):
        raise ValueError('one active sign required')
    axis=(both[:,0]==0).astype(int)
    site=np.stack([col,row],axis=1)+.5-.5*both
    site[:,0]%=m.NX
    return site,axis,both.sum(axis=1).astype(int)


def sky_cut(tag,ra,dec):
    lat=SkyCoord(ra,dec,unit='deg').galactic.b.deg
    return (abs(lat)>20.02)&(dec>=-34.48 if tag=='nvss' else dec< -35.52)


def assignment(tag,t,flag,ra,dec):
    targets=q.rp.targets(tag)
    loc=q.indices(t,targets)
    pairs=q.rp.data(targets,tag)
    keep=(loc[pairs['center']]>=0)&(pairs['slot']==0)
    match=loc[pairs['center'][keep]]
    def hit(x,y):
        offset=60.*abs(q.rp.p.geo.vector(t.ra.values,t.dec.values,x,y))
        if offset.max()+40.>=q.rp.p.LIMIT:
            raise ValueError('incomplete radio cap')
        sep=60.*abs(q.rp.p.geo.vector(x[match],y[match],pairs['ra'][keep],pairs['dec'][keep]))
        return np.bincount(match[sep<=40.],minlength=len(t))>0
    np.testing.assert_equal(hit((t.ra.values-.5/120.)%360.,t.dec.values+.5/120.),flag)
    return hit(ra,dec)


def initial(tag):
    raw,flag=a.sample(tag)
    active=(raw.x.values%3==1)^(raw.y.values%3==1)
    t=raw[active].reset_index(drop=True)
    u,v=t.x.values.astype(int),t.y.values.astype(int)
    site,axis,s=common(u,v)
    x,y=site.T
    for sign in [-1,1]:
        option=site-.5
        option[np.arange(len(s)),axis]+=.5*sign
        option[:,0]%=m.NX
        np.testing.assert_equal(option,np.rint(option))
        again,b,trial=common(*option.astype(int).T)
        np.testing.assert_equal(again,site)
        np.testing.assert_equal(axis,b)
        assert (trial==sign).all()
    if len(np.unique(site,axis=0))!=len(u):
        raise ValueError('shared position')
    ra,dec=m.x.coordinates(y,x)
    hit=assignment(tag,t,flag[active],ra,dec)
    orient=np.column_stack(q.o.lc.orient(ra,dec))
    label=(s!=orient[np.arange(len(s)),axis]).astype(int)
    return dict(u=u,v=v,site=site,axis=axis,sign=s,hit=hit,orient=orient,label=label,
            cosine=np.cos(np.deg2rad(dec)),cell=rs.sky_blocks(ra,dec),sky=sky_cut(tag,ra,dec))


def positions(site,science,halfwidth,halfheight):
    x,y=site.T
    dy,dx=np.mgrid[-halfheight:halfheight+1,-halfwidth:halfwidth+1]
    row=np.floor(y[:,None]).astype(int)+dy.ravel()
    col=np.floor(x[:,None]).astype(int)+dx.ravel()
    lat=(row+(.5 if science else 0.)-7560.)*m.STEP
    d,w,n=a.distance((y[:,None]-7560.)*m.STEP,lat,(col-x[:,None])*m.STEP)
    r=2.*np.arcsin(np.sqrt(d)*.5)/m.ARCMIN
    # A west-active field can have pixels exactly on integer meridian radii.
    r=np.where(abs(r-np.rint(r))<=TOL,np.rint(r),r)
    bound=(abs(dx.ravel())==halfwidth)|(abs(dy.ravel())==halfheight)
    if np.any(r[:,bound]<(8 if science else 5)):
        raise ArithmeticError('truncated grid')
    return r,w,n,lat,row,col%m.NX


def eligible(site,u,v,masks,width):
    f,s,i=masks
    r,_,_,_,row,col=positions(site,False,25,12)
    dy=row-v[:,None]
    dx=(col-u[:,None]+m.NX//2)%m.NX-m.NX//2
    own=(abs(dy)<=5)&(abs(dx)<=width[v[:,None],dy.clip(-5,5)+5])
    keep=r<5.
    if np.any(own&~keep):
        raise ValueError('lost own disk')
    idx=row.clip(0,m.NY-1),col
    valid=(row>=0)&(row<m.NY)&(f[idx]>.99)&(i[idx]==128)&(s[idx]==128+own.astype(int))
    return (valid|~keep).all(axis=1)


def fit(site,masks,maps):
    r,w,n,lat,v,u=positions(site,True,40,19)
    field,j=np.nonzero((r>=4.)&(r<8.))
    h=r[field,j]
    step=np.floor(h).astype(int)
    k=N*field+step-4
    u,v=u[field,j],v[field,j]
    _,clean=m.masks_at(masks,u,v)
    num=N*len(site)
    count=np.bincount(k,minlength=num)
    if count.min()<50:
        raise ValueError('ring sampling')
    valid=np.bincount(k[~clean],minlength=num)==0
    norm=np.hypot(w[field,j],n[field,j])
    area=np.cos(lat[field,j])
    g=[np.ones_like(h),h-step-.5,w[field,j]/norm,n[field,j]/norm]
    mat=e.equations(k,area,g,num)
    if np.linalg.cond(mat).max()>=40.:
        raise ValueError('condition')
    right=np.zeros((num,4,4))
    use=valid[k]
    idx=v[use],u[use]
    for f,(img,scale) in enumerate(zip(maps,m.SCALES,strict=True)):
        x=img[idx].astype(float)*scale*area[use]
        for b,col in enumerate(g):
            right[:,b,f]=np.bincount(k[use],x*col[use],minlength=num)
    z=np.linalg.solve(mat,right).swapaxes(1,2)
    if not np.isfinite(z).all() or np.any(z[~valid]!=0):
        raise ValueError('invalid ring')
    edge=np.bincount(k[abs(h-step)<=TOL],minlength=num)
    return z.reshape(-1,N,4,4),valid.reshape(-1,N),count.reshape(-1,N),edge.reshape(-1,N)


def reduce(d,masks,maps):
    grid=m.x.g.Grid(m.NY,m.NX,7560)
    shape=m.x.g.disk(grid,6.*m.x.SCALE)
    site=d['site']
    order=np.argsort(site[:,1],kind='stable')
    good=np.zeros(len(site),bool)
    ok=np.zeros((len(site),N),bool)
    n=np.zeros_like(ok,dtype=int)
    edge=n.copy()
    profile=np.zeros((len(site),N,4,4))
    for i in range(0,len(order),128):
        k=order[i:i+128]
        good[k]=eligible(site[k],d['u'][k],d['v'][k],masks,shape)
        profile[k],ok[k],n[k],edge[k]=fit(site[k],masks,maps)
    return dict(support=good,valid=ok,profile=profile,pixels=n,boundary=edge)


def build(d):
    m.pr.check_inputs(m.x.FILES+m.MAPS)
    with ExitStack() as stack:
        masks,maps=m.images(stack)
        return reduce(d,masks,maps)


def collect(tag,read_only=True):
    d=initial(tag)
    key=signature(Path(__file__),Path(e.__file__),Path(a.__file__),Path(m.__file__),
        m.pr.DATA/'checksums.json',m.pr.DATA/'sources.json',tag,*d.values())
    path=BASE/(tag+'.npz')
    if read_only and not path.exists():
        raise ValueError('run microwave_axis_pixel first')
    raw=m.pr.cached(path,key,lambda:build(d))
    if not read_only:
        print(tag,len(d['u']),path.stat().st_size,flush=True)
    return dict(**d,**raw)


def select(d):
    k=d['sky']&d['support']&d['valid'].all(axis=1)
    b={n:v[k] for n,v in d.items() if n not in ['support','valid','pixels','boundary','sky']}
    return dict(**b,image=b['profile'][:,:,:,2:])


def run():
    rows=[]
    for tag in q.rp.TAGS:
        raw=collect(tag,False)
        d=select(raw)
        for j,name in enumerate(['west','north']):
            u=raw['axis']==j
            k=d['axis']==j
            strict=u&raw['sky']&raw['support']
            use=strict&raw['valid'].all(axis=1)
            assert k.sum()==use.sum()
            rows.append(dict(tag=tag,axis=name,candidates=u.sum(),strict=strict.sum(),fields=k.sum(),
               hit=d['hit'][k].sum(),favored=(d['label'][k]==0).sum(),pixels=raw['pixels'][use].sum(),
               boundary=raw['boundary'][use].sum()))
            print(rows[-1],flush=True)
    a.h.write('axis_coverage',rows)


if __name__=='__main__':
    run()
