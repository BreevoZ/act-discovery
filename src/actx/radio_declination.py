"""Z71. Separate sky changes and learning effects in geographic transfer."""
import numpy as np
import pandas as pd
from . import radio_cost as c
from .compact import write_csv

z,b,a=c.z,c.b,c.a
BANDS=['middle',*c.GROUPS[2:]]
METHODS=['unconstrained','both']
CASES=['main','compose','longitude','belt','upper','stable','ten','ra']
PARTS=['common','control','endpoint','total']
SIDES=['N','S']


def write(key,rows):
    write_csv(b.o.ROOT/'results'/('radio_declination_'+key+'.csv'),pd.DataFrame(rows))


def coords(cells):
    d=z.directions(cells)
    lon=np.arctan2(d[:,1],d[:,0])%(2.*np.pi)
    # Snap centers exactly on a boundary to the right interval.
    ra=np.round(np.rad2deg(lon),10)%360.
    return ra,(cells//1000+.5)*6.-90.


def sides(s,case):
    ra,dec=coords(s.cells)
    ok=np.abs(dec)<6. if case=='belt' else np.ones(len(dec),bool)
    first=ra<180. if case=='ra' else dec>0.
    return ok,np.stack([first&ok,~first&ok]).astype(float)


def weights(s,case,keep):
    ok,region=sides(s,case)
    w=keep[:,None,:]*region
    if case=='longitude':
        ra,_=coords(s.cells)
        ix=(ra//30).astype(int)
        assigned=np.eye(12)[ix]*s.n[:,2:].sum(axis=1)[:,None]
        counts=w@assigned
        total=counts.sum(axis=1,keepdims=True)
        factor=counts[:,::-1]/np.where(total>0.,total,1.)
        w*=factor[:,:,ix]
        common=w@assigned
        np.testing.assert_allclose(common[:,0],common[:,1],atol=1.e-8)
    if np.any(w.sum(axis=-1)==0):
        raise ValueError('one sided support')
    return w


def pool(w,x):
    return (w@x.reshape(len(x),-1)).reshape(w.shape[:-1]+x.shape[1:])


def samples(s,w,case):
    raw=pool(w,s.train)
    anchor=pool(w,s.stack)/pool(w,s.size)[...,None]
    target=pool(w,s.x)[:,:,2:]
    n=pool(w,s.n)[:,:,2:]
    per=target/n[...,None]
    shares=n.copy()
    if case=='upper':
        shares[:,:,0]=0.
    count=shares.sum(axis=-1)
    shares/=count[...,None]
    if case=='compose':
        shares[:]=shares.mean(axis=1,keepdims=True)
    middle=np.sum(shares[...,None]*per,axis=2,keepdims=True)
    fields=np.concatenate([middle,per],axis=2)
    mass=np.concatenate([count[...,None],n],axis=2)
    return raw,anchor,fields,mass


def fit(moment,anchors):
    """All four control-side by calibration-side fits."""
    w=a.least_squares(moment,c.D)[:,:,None,:,:]
    m=anchors[:,None,:,:,:c.D]
    r=anchors[:,None,:,:,c.D:]-m@a.tr(w)
    delta=a.adjust(moment[:,:,None,:c.D,:c.D],m,r)
    return np.stack([np.broadcast_to(w,delta.slope.shape),w+delta.slope],axis=3)


def split(x,w):
    """x by deletion, side, group, input+target. w by deletion, c, a, model, T, input."""
    u=x[:,0,None,:,:c.D]
    v=x[:,1,None,:,:c.D]
    r=x[:,0,None,:,c.D:]
    t=x[:,1,None,:,c.D:]
    nn,ns,sn,ss=[a.tr(w[:,i,j]) for i,j in [(0,0),(0,1),(1,0),(1,1)]]
    mean=.5*(u+v)
    midpoint=.5*(nn+ss)
    terms={'N_from_S':r-u@ss,'S_from_N':t-v@nn,
           'N_from_N':r-u@nn,'S_from_S':t-v@ss,
           'common':r-t-(u-v)@midpoint,'control':.5*mean@(nn+ns-sn-ss),
           'endpoint':.5*mean@(nn+sn-ns-ss)}
    terms['total']=terms['N_from_S']-terms['S_from_N']
    terms['own']=terms['N_from_N']-terms['S_from_S']
    terms['N_fixed']=r-u@midpoint
    terms['S_fixed']=t-v@midpoint
    np.testing.assert_allclose(terms['common']+terms['control']+terms['endpoint'],
                               terms['total'],atol=1.e-10)
    np.testing.assert_allclose(2.*terms['common'],terms['own']+terms['total'],atol=1.e-10)
    np.testing.assert_allclose(terms['endpoint'][:,0],0.,atol=1.e-10)
    return terms


def estimates(s,case,scale):
    ok,region=sides(s,case)
    ids=z.p.group(s.cells,scale)
    keys=np.unique(ids[ok])
    take=np.vstack([np.ones(len(ids)),keys[:,None]!=ids])
    w=weights(s,case,take)
    raw,anchor,x,mass=samples(s,w,case)
    moment=c.second(raw)
    coeff=fit(moment,anchor)
    terms=split(x,coeff)
    rms=np.sqrt(moment.diagonal(axis1=-2,axis2=-1))
    return len(keys),mass[0],terms,x,rms,raw[0,:,0,0]


def info(y):
    return dict(value=y[0],se=z.se(y[1:]),lo_delete=y[1:].min(),hi_delete=y[1:].max())


def describe(s,case,scale,out):
    blocks,mass,terms,x,rms,counts=estimates(s,case,scale)
    base=dict(case=case,width=scale[0],offset=scale[1],blocks=blocks)
    fine=scale==(6,0)
    print(base,mass[:,0],flush=True)
    for j,name in enumerate(b.FEATURES):
        if not fine and name not in c.TERMS:
            continue
        if fine:
            for field,y in zip(['B','Y','T'],[j,c.K+j,c.D+j],strict=True):
                for l,side in enumerate(SIDES):
                    out['control'].append(dict(**base,map=field,term=name,side=side,
                                n=counts[l],**info(rms[:,l,y])))
        for i,band in enumerate(BANDS):
            meta=dict(**base,n_N=mass[0,i],n_S=mass[1,i],band=band,term=name)
            if fine:
                for field,y in zip(['B','Y','T'],[j,c.K+j,c.D+j],strict=True):
                    north=x[:,0,i,y]
                    south=x[:,1,i,y]
                    out['stack'].append(dict(**meta,map=field,N=north[0],S=south[0],
                                              **info(north-south)))
            for h,model in enumerate(METHODS):
                if not fine and h!=1:
                    continue
                for k,values in terms.items():
                    if not fine and k not in PARTS:
                        continue
                    key='main' if fine else 'coarse'
                    out[key].append(dict(**meta,model=model,part=k,**info(values[:,h,i,j])))


def tests(out):
    x=pd.DataFrame(out['main']+out['coarse'])
    y=x[(x['case']=='main')&(x.model=='both')&x.term.isin(c.TERMS)]
    for (band,term,part),q in y.groupby(['band','term','part']):
        if band=='middle' and part in PARTS:
            multiplicity=8
        elif band!='middle' and part=='total':
            multiplicity=6
        else:
            continue
        if len(q)!=7:
            raise ValueError('geographic tests')
        h=q[q.width==6].iloc[0]
        low,high=c.bounds(q.value,q.se,q.blocks-1,multiplicity)
        out['test'].append(dict(band=band,term=term,part=part,family=multiplicity,n_N=h.n_N,
             n_S=h.n_S,value=h.value,se=h.se,max_se=q.se.max(),low=low,high=high,
             min_delete=q.lo_delete.min(),max_delete=q.hi_delete.max()))


def compare(out):
    ref=pd.read_csv(b.o.ROOT/'results/radio_cost_main.csv')
    y=pd.DataFrame(out['main'])
    for side,part in [('north','N_from_S'),('south','S_from_N')]:
        left=ref[(ref['case']==side)&ref.model.isin(METHODS)&ref.band.isin(BANDS)]
        right=y[(y['case']=='main')&(y.part==part)&(y.band!='middle')]
        pair=left.merge(right,on=['model','term','band'],validate='1:1')
        if len(pair)!=len(METHODS)*len(b.FEATURES)*3:
            raise ValueError('incomplete Z70 check')
        for col in ['value','se','lo_delete','hi_delete']:
            np.testing.assert_allclose(pair[col+'_x'],pair[col+'_y'],atol=1.e-10)


def run():
    out={key:[] for key in ['main','coarse','stack','control','test']}
    data=b.collect()
    s=c.inputs(data)
    for case in CASES:
        current=c.inputs(data,case) if case in ['stable','ten'] else s
        for scale in [(6,0),*z.m.SCALES] if case=='main' else [(6,0)]:
            describe(current,case,scale,out)
    compare(out)
    tests(out)
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for key,rows in out.items():
        write(key,rows)


if __name__=='__main__':
    run()
