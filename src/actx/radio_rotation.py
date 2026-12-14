"""Z62b. Separate azimuthal covariances from changes in a cluster-radius average."""
import numpy as np
import pandas as pd
from . import radio_rotation_data as r

o,c,d,z,rs=r.o,r.c,r.d,r.z,r.rs
CASES=['O','B','H','U','O-B','H-U']
STAGES=['all','D','A','joint','D_change','A_change','joint_change','exchange']
FAMILY=['O','B','O-B','H-U']
PRIMARY=[CASES.index(k) for k in FAMILY]
EPS=1.e-11


def survival(bits,j):
    d,a=z.design(bits,j)
    return np.stack([np.ones_like(d),~d,~a,~(d|a)],axis=-1)


def estimates(v0,y0,v,y,valid):
    """Return contributions to four ratio estimators. Each anchor receives unit weight."""
    n=valid.sum(axis=1)
    if (n==0).any():
        raise ValueError('no angular control')
    w=valid.astype(float)/n[:,None]
    av=np.einsum('na,nad->nd',w,v)
    ay=np.einsum('na,nam->nm',w,y)
    h=np.einsum('na,nad,nam->ndm',w,v,y)
    num=np.stack([v0[:,:,None]*y0[:,None,:],v0[:,:,None]*ay[:,None,:],
                  h,av[:,:,None]*ay[:,None,:]],axis=1)
    den=np.stack([v0,v0,av,av],axis=1)
    return np.concatenate([den[:,:,:,None],num],axis=-1)


def values(v):
    """From normalized estimates to four cuts, three changes and one exchange."""
    op=np.concatenate([v,v[...,1:,:]-v[...,:1,:],v[...,1:2,:]-v[...,2:3,:]],axis=-2)
    return np.concatenate([op,op[...,:1,:,:]-op[...,1:2,:,:],
                              op[...,2:3,:,:]-op[...,3:4,:,:]],axis=-3)


def project(t):
    m=t[...,0:1]
    if (m<=0.).any():
        raise ValueError('no survivors')
    return values(t[...,1:]/m)


def point(t):
    total=t.sum(axis=0)
    value=project(total)
    loo=project(total-t)
    se=np.sqrt(len(t)-1.)*loo.std(axis=0)
    return value,se,loo


def influence(t):
    total=t.sum(axis=0)
    mass=total[...,0:1]
    return values((t[...,1:]-t[...,0:1]*(total[...,1:]/mass))/mass)


def targets(v):
    return v[...,PRIMARY,-1,0]


def inference(cell,sums,scale=(6,0),reps=c.m.REPS,signs=c.m.SIGNS):
    b,_,t=rs.counts(c.g.r.region(cell,*scale),sums[:,:,:,:2])
    n=len(b)
    mu,se,loo=map(targets,point(t))
    score=targets(influence(t))
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=EPS)
    rng=np.random.default_rng(rs.SEED)
    draws=[]
    for i in range(0,reps,1000):
        mult=rng.multinomial(n,np.full(n,1./n),size=min(1000,reps-i))
        v=(mult@t.reshape(n,-1)).reshape((-1,)+t.shape[1:])
        draws.append(targets(project(v)))
    pct=np.percentile(np.concatenate(draws),[.5,2.5,97.5,99.5],axis=0)
    rng=np.random.default_rng(rs.SEED+1)
    hits=np.zeros(len(mu),int)
    for i in range(0,signs,2000):
        k=rng.integers(0,2,size=(min(signs-i,2000),n),dtype=np.int8)
        hits+=(abs((2.*k-1.)@score)>=abs(mu)-1.e-12*abs(score).sum(axis=0)).sum(axis=0)
    pv=(1.+hits)/(1.+signs)
    adj=rs.holm(pv)
    return [dict(width=scale[0],offset=scale[1],case=label,blocks=n,value=mu[j],
                  se=se[j],lo_delete=loo[:,j].min(),hi_delete=loo[:,j].max(),
                  reps=reps,lo99=pct[0,j],lo95=pct[1,j],hi95=pct[2,j],hi99=pct[3,j],
                  signs=signs,p=pv[j],holm=adj[j]) for j,label in enumerate(FAMILY)]


def profile(t,values,pick,tag,variant,radius):
    tab=t[pick]
    cell,counts,sums=rs.counts(tab.block.values,values[pick])
    centers,n,halo=rs.counts(tab.center.values,values[pick])
    mu,se,loo=point(sums)
    _,_,leave=point(halo)
    info=dict(sample=tag,variant=variant,radius=radius,anchors=len(tab),blocks=len(cell),
              largest=counts.max()/counts.sum(),centers=len(centers),max_center=n.max()/n.sum())
    rows=[]
    detail=variant=='main' and radius==d.RADII[d.MAIN]
    for i,case in enumerate(CASES):
        for j,stage in enumerate(STAGES):
            if not detail and stage!='exchange':
                continue
            for k,name in enumerate(d.MAPS):
                if not detail and k!=0:
                    continue
                h=i,j,k
                rows.append(dict(**info,case=case,stage=stage,map=name,value=mu[h],se=se[h],
                      lo_delete=loo[(slice(None),)+h].min(),hi_delete=loo[(slice(None),)+h].max(),
                      lo_center=leave[(slice(None),)+h].min(),hi_center=leave[(slice(None),)+h].max()))
    return rows,cell,sums

def radial(t,terms,pick,tag):
    """Decompose at actual weights. Preserve the global veto denominator in each band."""
    tab=t[pick]
    v=terms[pick,:,:,:2]
    b=tab.block.values
    cell,ib=np.unique(b,return_inverse=True)
    _,_,total=rs.counts(ib,v)
    weight=total[...,0]
    mass=weight.sum(axis=0)
    if np.any(mass<=weight.max(axis=0)):
        raise ValueError('insufficient blocks')
    radius=tab.r.values
    parts=[('core',radius<=2.1),('outer',radius>2.1),('center',radius<=1.),
           ('inner',(radius>1.)&(radius<=2.1)),('near_ring',(radius>2.1)&(radius<=3.)),
           ('mid',(radius>3.)&(radius<=5.)),('far',radius>5.),
           ('compatible',tab.dz.values<=.04),('other_z',tab.dz.values>.04)]
    out=[]
    for key,i in parts:
        _,_,sums=rs.counts(ib,v*i[:,None,None,None])
        full=sums.sum(axis=0)/mass[...,None]
        loo=(sums.sum(axis=0)-sums)/(mass-weight)[...,None]
        diff=values(full)
        se=np.sqrt(len(cell)-1.)*values(loo).std(axis=0)
        for j,label in enumerate(CASES):
            out.append(dict(sample=tag,region=key,case=label,count=i.sum(),fraction=i.mean(),
                d_share=diff[j,1,0],a_share=diff[j,2,0],shift=diff[j,-1,0],
                shift_se=se[j,-1,0],contribution=diff[j,-1,1],se=se[j,-1,1]))
    return out


def block_rows(keys,t):
    out=[]
    for i,k in enumerate(keys):
        for j,label in enumerate(CASES[:4]):
            out.append(dict(cell=k,case=label,anchors=t[i,j,0,0],
                     d_weight=t[i,j,1,0],d_sum=t[i,j,1,1],
                     a_weight=t[i,j,2,0],a_sum=t[i,j,2,1]))
    return out


def original(tab,bits,y):
    out=[]
    west=tab.west.values
    cells=rs.sky_blocks(tab.ra.values,tab.dec.values)
    disk,ann=z.design(bits,d.MAIN)
    for tag,use in r.samples(tab).items():
        if not np.all(west[use]):
            continue
        name='ACT_in' if tag=='west' else tag
        out.extend(c.all_lrg(name,use,cells,disk,ann,y))
    return out


def inputs():
    q,s,measure,info=c.g.inputs()
    t=r.anchors(q,s)
    i=t.anchor.values
    y=measure[i,...,0]-measure[i,...,1]
    return t,info['mask'][i,0],y,r.collect(t)


def run():
    t,bits,y,ctrl=inputs()
    out={k:[] for k in ['main','check','block','coarse','radial']}
    out['original']=original(t,bits,y[:,0,d.MAIN])
    groups=r.samples(t)
    keep=ctrl['valid']
    n=keep.sum(axis=1)
    for j,radius in enumerate(d.RADII):
        v0=survival(bits,j)
        v=survival(ctrl['bits'],j)
        # A sample with zero rotations never enters a ratio.
        def compute(valid):
            idx=np.flatnonzero(valid.any(axis=1))
            num=estimates(v0[idx],y[idx,:,j],v[idx],ctrl['field'][idx,:,:,j],valid[idx])
            terms=np.zeros((len(t),)+num.shape[1:])
            terms[idx]=num
            return terms
        terms=compute(keep)
        for tag,use in groups.items():
            pick=use&(n>=8)
            rows,cell,sums=profile(t,terms,pick,tag,'main',radius)
            out['main'].extend(rows)
            if j!=d.MAIN:
                continue
            out['radial'].extend(radial(t,terms,pick,tag))
            if tag=='east':
                out['block']=block_rows(cell,sums)
                out['test']=inference(cell,sums)
                print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
                for scale in c.COARSE:
                    out['coarse'].extend(inference(cell,sums,scale))
            for key,condition in [('all_angles',n==16),('one_angle',n>0),('core',pick&(t.r.values<=2.1)),
                     ('outer',pick&(t.r.values>2.1)),('far',pick&(t.r.values>5.)),
                     ('agree',pick&(t.dz.values<=.04)),('other_z',pick&(t.dz.values>.04)),
                     ('no_mutual',pick&~t.mutual.values)]:
                sub=use&condition
                rows,_,_=profile(t,terms,sub,tag,key,radius)
                out['check'].extend(rows)
        if j==d.MAIN:
            for key,selected in [('opposite',np.cos(r.DELTA)<0.),
                  ('even',np.arange(r.SLOTS)%2==0),('odd',np.arange(r.SLOTS)%2==1)]:
                valid=keep&selected
                alt=compute(valid)
                for tag,use in groups.items():
                    pick=use&(n>=8)&(valid.sum(axis=1)>=4)
                    out['check'].extend(profile(t,alt,pick,tag,key,radius)[0])
                del alt
        del terms
    # Verify that the western, all-anchor exchange agrees including all original positions.
    old=pd.read_csv(o.ROOT/'results'/'radio_cluster_all.csv').sort_values(['sample','stage'])
    new=pd.DataFrame(out['original']).sort_values(['sample','stage'])
    old=old[old['sample'].isin(new['sample'])]
    pd.testing.assert_frame_equal(old.reset_index(drop=True),new.reset_index(drop=True),
                                 check_exact=False,atol=1.e-10,rtol=1.e-10)
    for name,rows in out.items():
        r.write(name,rows)


if __name__=='__main__':
    run()
