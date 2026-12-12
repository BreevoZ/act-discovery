"""X3b. Displace the optical positions in longitude and on complete geodesic circles."""
from time import monotonic
import numpy as np
import pandas as pd
from .planck_io import atomic,galactic,buffer,mask,mask_values,FOLDER
from .planck_window import maps,grid,loc,load,OUT,designs
from .planck_power import filtered
from .tomo_shifts import DISTANCES,OFFSETS,ringfilters
from .scale_analysis import envelope

PRIMARY=['long','330']


def frames(ell,h,q,joint):
    n=len(q)
    keep=np.empty((n,len(OFFSETS)),bool)
    shift=np.empty((n,len(OFFSETS),len(PRIMARY)*len(h)))
    rings=np.empty((n,len(DISTANCES),len(PRIMARY)*len(h)))
    where=loc(q.ra.values,q.dec.values)
    g=grid()
    def measure(u,kernel):
        return np.column_stack([filtered(ell,h,g[k]*kernel,u) for k in PRIMARY])
    for i,d in enumerate(OFFSETS):
        x=(q.ra.values+d)%360.
        y=q.dec.values
        valid=mask(galactic(x,y))
        keep[:,i]=valid&((mask_values('baseline',x,y)[0]>.99) if joint else (buffer(x,y)>1.))
        shift[:,i]=measure(loc(x,y),1.)
    assert keep[:,len(DISTANCES)-1].all()
    for i,v in enumerate(ringfilters(DISTANCES,int(ell.max()))):
        rings[:,i]=measure(where,v)
    np.testing.assert_allclose(shift[:,len(DISTANCES)-1],rings[:,0],atol=2.e-10)
    return keep,shift,rings


def outcomes(v,joint):
    fields={}
    n=2 if joint else 1
    for i,k in enumerate(PRIMARY):
        fields['MV_'+k]=v[:,i*n]
        if joint:
            fields['act_'+k]=v[:,i*n+1]
            fields['gap_'+k]=v[:,i*n]-v[:,i*n+1]
    return pd.DataFrame(fields)


def summarize(fits,labels,meta,seed,storage):
    blocks=np.unique(np.concatenate([f.block for f in fits]))
    for j,key in enumerate(fits[0].names):
        scores=np.zeros((len(blocks),len(fits)))
        for i,f in enumerate(fits):
            scores[np.searchsorted(blocks,f.block),i]=f.scores[:,j]
        crit=envelope(scores,seed+j)
        distant=np.abs(labels)>=2.
        crit2=envelope(scores[:,distant],seed+100+j)
        storage.append(pd.DataFrame(scores,index=blocks))
        for i,f in enumerate(fits):
            yield dict(**meta,field=key,offset=labels[i],blocks=len(f.block),value=f.mean[j],se=f.se[j],
                       t=f.mean[j]/f.se[j],critical_all=crit,critical_far=crit2,seed_all=seed+j,seed_far=seed+100+j)


def measure(q,joint,data,storage):
    keep,shift,rings=data
    area='joint' if joint else 'distant'
    rows=[]
    for r,(kind,v) in enumerate([('shift',shift),('guard',shift),('ring',rings)]):
        orders=['M','M_at_B','B_at_M']
        labels=DISTANCES if kind=='ring' else OFFSETS
        fits={k:[] for k in orders}
        sizes=[]
        if kind!='guard':
            ds=dict(designs(q,orders))
        for j,d in enumerate(labels):
            t=v[:,j,:]
            if kind=='guard':
                subset=keep[:,j]
                sample=q[subset].reset_index(drop=True)
                y=outcomes(t[subset],joint)
                active=designs(sample,orders)
            else:
                y=outcomes(t,joint)
                active=ds.items()
            for tag,u in active:
                f=u.evaluate(y)
                fits[tag].append(f)
            sizes.append(len(y))
        for z,tag in enumerate(orders):
            meta=dict(area=area,ordering=tag,method=kind)
            seed=32462+1000*z+5000*r+20000*int(joint)
            summary=summarize(fits[tag],labels,meta,seed,storage)
            rows.extend(dict(n=sizes[i%len(labels)],**u) for i,u in enumerate(summary))
    return pd.DataFrame(rows)


def adjust(table,scores,seed,draws=49999):
    z=scores/np.linalg.norm(scores,axis=0)
    rng=np.random.default_rng(seed)
    extreme=[]
    for i in range(0,draws,1000):
        v=rng.integers(0,2,size=(min(draws-i,1000),len(z)))*2.-1.
        extreme.append(np.abs(v@z).max(axis=1))
    t=np.sort(np.concatenate(extreme))
    return table.assign(draws=draws,seed=seed,critical=np.quantile(t,.95),
        p_global=(draws+1.-np.searchsorted(t,abs(table.t)))/(draws+1.))


def global_checks(s,storage):
    y=pd.concat(storage,axis=1).fillna(0.).values
    assert y.shape[1]==len(s)
    far=s.offset.abs()>=2.
    u=adjust(s.loc[far].copy(),y[:,far],38431)
    f=s[(s.offset>0.)&(s.method!='ring')].copy()
    h=s[(s.offset<0.)&(s.method!='ring')].copy()
    labels=['area','ordering','method','field','offset']
    neg=h.assign(offset=-h.offset).reset_index().set_index(labels).loc[f.set_index(labels).index,'index'].values
    v=y[:,f.index]-y[:,neg]
    val=s.value.values[f.index]-s.value.values[neg]
    se=np.linalg.norm(v,axis=0)*np.sqrt(len(v)/(len(v)-1))
    d=f[labels].assign(value=val,se=se,t=val/se)
    a=adjust(d,v,410727)
    print('far / parity',u.p_global.min(),a.p_global.min(),flush=True)
    u.to_csv(OUT/'pr4_shifts_far.csv',index=False,float_format='%.12g')
    a.to_csv(OUT/'pr4_shifts_parity.csv',index=False,float_format='%.12g')


def run():
    t=monotonic()
    a,g=load()
    ell,m=maps(which=['MV','baseline'])
    allrows=[]
    storage=[]
    for area in ['distant','joint']:
        joint=area=='joint'
        k=(a.cohort=='main')&a[area]
        q=a[k].reset_index(drop=True)
        data=frames(ell,m if joint else m[:1],q,joint)
        keep,shift,rings=data
        np.testing.assert_allclose(rings[:,0,0],g.MV_long[k],atol=1.e-9)
        if joint:
            np.testing.assert_allclose(rings[:,0,1],q.act_baseline_long_beam,atol=1.e-9)
        atomic(FOLDER/('shifts_'+area+'.npz'),keep=keep,shift=shift,rings=rings,ids=q.id.values,
               distances=DISTANCES,offsets=OFFSETS,windows=PRIMARY)
        print(area,'fields',round(monotonic()-t,1),flush=True)
        out=measure(q,joint,data,storage)
        allrows.append(out)
        print(area,'fits',round(monotonic()-t,1),flush=True)
    s=pd.concat(allrows,ignore_index=True)
    global_checks(s,storage)
    u=s[(s.offset.abs()>=2.)&(s.t.abs()>=s.critical_far)]
    print('far exceeding within-series envelopes',len(u))
    print(u[['area','ordering','field','method','offset','t','critical_far']].head(12).round(4).to_string(index=False))
    s.to_csv(OUT/'pr4_shifts.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
