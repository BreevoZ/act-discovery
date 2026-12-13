"""Z18c. Conditional matched fits using survey columns and spectroscopic neighbors."""
from pathlib import Path
import numpy as np
from . import magnitude_project as p,velocity_magnitude_data as v
from . import companion_width as cw,dipole_marks as dm
from .compact import signature
from .pair_reference import check_inputs,cached

TAG='lrg'
MODES=['main','strict','low','high']
BASE=v.BASE/'selection'
SKY=['B','tsznull','y4','cib4','B_minus_T']
SURVEY=['dra','dec','z','z2','ntile','fraction','weight','I','C','Z',
        'sources4_wide','inpaint4_wide','strict']
BINS=['0_1.5','1.5_5','5_10','10_20']
ENV=[name+'_'+j for j in BINS for name in ['count','close','wing','control']]
OPTICAL=SURVEY+ENV
MARKS=OPTICAL+['sign_'+key for key in OPTICAL]
MODELS=list(p.MODELS)


def environment(d):
    np.testing.assert_array_equal(cw.EDGES[[0,1,4,5,6]],[0,1.5,5,10,20])
    table=cw.vd.catalog(TAG)
    neighbors=cw.Neighbors(table)
    out=np.empty((len(d),len(ENV)))
    # Bound temporary output even for the overlapping full redshift selection.
    for i in range(0,len(d),40000):
        xi=slice(i,i+40000)
        a=neighbors.count(d.iloc[xi],workers=4)
        out[xi]=np.column_stack([a[:,k:l,:].sum(axis=1)[:,[0,2,3,6]]
                                 for k,l in [(0,1),(1,4),(4,5),(5,6)]])
    b=out.reshape(len(out),-1,4)
    if (b[:,:,2]>b[:,:,1]).any() or (b[:,:,1]+b[:,:,3]>b[:,:,0]).any():
        raise ValueError('inconsistent window')
    print('neighbor means',np.round(out.mean(axis=0),4),flush=True)
    return out


def prepare():
    check_inputs(['lrg_ngc','lrg_sgc'])
    a,q,b,t,block=v.prepare(TAG)
    tr=dm.r.TAGS.index(TAG)
    d=dm.enrich(a.assign(tracer=tr))
    sky=np.stack([b,t[:,:,0],t[:,:,2],t[:,:,1],b-t[:,:,0]],axis=1)[:,:,:2].copy()
    del b,t
    optical=environment(d)
    return d,q,block,sky,optical


def survey(d):
    dec=d.dec.to_numpy()
    ra=np.deg2rad(d.ra.to_numpy())
    center=np.angle(np.exp(1j*ra).mean())
    dra=np.rad2deg(np.angle(np.exp(1j*(ra-center))))*np.cos(np.deg2rad(dec.mean()))
    z=d.z.values
    m=d[SURVEY[4:]].to_numpy(dtype=float)
    return np.column_stack([dra,dec-dec.mean(),z,z**2,m])


def build(data,mode):
    d,q,block,sky,optical=data
    use,h,width=v.selection(d,q,mode)
    by=d.groupby('block').indices
    shape=(len(block),len(MODELS))
    gram=np.zeros(shape+(shape[1],))
    total=np.zeros(shape+(len(SKY),2))
    marks=np.zeros(shape+(len(MARKS),))
    raw=np.zeros((len(block),2,len(MARKS)))
    ranks=np.zeros(shape,int)
    support=np.zeros((len(block),2),int)
    bias=np.zeros(shape+(2,))
    for i,k in enumerate(block):
        idx=by[k]
        j=idx[use[idx]]
        if not len(j):
            continue
        s=survey(d.iloc[j])
        e=optical[j]
        z=d.z.values[j]
        w,ranks[i],free=p.project(q[j],h[j],z,s,e,width)
        obs=p.signed(q[j],np.column_stack([s,e]))
        raw[i,0]=obs.sum(axis=0)
        raw[i,1]=(obs**2).sum(axis=0)
        marks[i]=w.T@obs
        gram[i]=w.T@w
        total[i]=(w.T@sky[j].reshape(len(j),-1)).reshape(total.shape[1:])
        support[i]=len(j),free
        for u,x in enumerate(w.T):
            bias[i,u]=p.m.sharp(abs(q[j]),h[j],x),p.m.sharp(z,2*h[j]+(q[j]>0),x)
        if i%72==71:
            print(mode,i+1,'regions',flush=True)
    if not (np.all(support[:,1:]-ranks>=0) and support[:,0].sum()==use.sum()):
        raise ArithmeticError('support or rank')
    return dict(block=block,gram=gram,total=total,marks=marks,raw=raw,
                ranks=ranks,support=support,bias=bias)


def collect():
    data=None
    key=signature(v.d.key(TAG),Path(__file__),*[Path(m.__file__) for m in (p,p.m,v,cw,cw.c,dm,dm.r)],
                  Path(cw.__file__).with_suffix('.cpp'),SURVEY,ENV,SKY,MODELS)
    for mode in MODES:
        def construct():
            nonlocal data
            if data is None:
                data=prepare()
            return build(data,mode)
        z=cached(BASE/f'{mode}.npz',signature(key,mode),construct)
        print(mode,'exposure',np.round(np.diag(z['gram'].sum(axis=0)),3),flush=True)
        yield mode,z


if __name__=='__main__':
    for _ in collect():
        pass
