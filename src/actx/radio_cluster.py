"""Z62. Radio vetoes inside and outside X-ray and microwave cluster neighborhoods."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import catalog,radio_aperture as g
from .compact import write_csv

m,p,d,rs=g.m,g.p,g.d,g.rs
o=d.o
WINDOW=10.
PAIRS=[('X_in',None),('X_in','X_out'),('X_only',None),('X_only','X_out')]
COARSE=[(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_cluster_'+key+'.csv'),pd.DataFrame(rows))


@dataclass
class Catalog:
    ra: np.ndarray
    dec: np.ndarray
    z: np.ndarray


@dataclass
class Closest:
    sep: np.ndarray
    row: np.ndarray
    dz: np.ndarray


def clusters():
    o.pr.check_inputs(['xray','act'])
    with catalog.table('xray') as t:
        x=Catalog(*(t[k].astype(float) for k in ['RA_XFIT','DEC_XFIT','BEST_Z']))
    with catalog.table('act') as t:
        a=Catalog(*(t[k].astype(float) for k in ['RADeg','decDeg','redshift']))
    if (len(x.z),len(a.z))!=(12247,10040) or not np.isfinite(np.r_[x.z,a.z]).all():
        raise ValueError('cluster catalogs')
    return x,a


def nearest(target,cl):
    tr=cKDTree(o.rb.xyz(cl.ra,cl.dec))
    v,j=tr.query(o.rb.xyz(target.ra,target.dec),workers=3)
    theta=abs(o.geo.vector(target.ra,target.dec,cl.ra[j],cl.dec[j]))
    np.testing.assert_allclose(theta,2.*np.arcsin(.5*v)/o.geo.ARCMIN,atol=1.e-8,rtol=0.)
    return Closest(theta,j,abs(target.z-cl.z[j]))


def proximity(q,s):
    x,a=clusters()
    galaxies=Catalog(q.ra.values,q.dec.values,q.z.values)
    west=o.SkyCoord(galaxies.ra,galaxies.dec,unit='deg').galactic.l.deg>180.
    cx,ca=nearest(galaxies,x),nearest(galaxies,a)
    np.testing.assert_equal(np.ceil(ca.sep*60000.),s['cluster_mas'])
    return west,cx,ca,nearest(x,a)


def regions(west,x,a,pair,wide=WINDOW):
    """A cross-match labels the nearest X-ray center, independent of the ACT-to-LRG distance."""
    xin=x.sep<=wide
    ain=a.sep<=wide
    coincident=pair.sep[x.row]<=5.
    entries={'X_in':xin,'X_out':~xin,'X_only':xin&~coincident,
             'X_both':xin&coincident,'X_strict':xin&~coincident&~ain,
             'ACT_in':ain,'ACT_out':~ain}
    return {k:west&use for k,use in entries.items()}


def ratios(cells,w,t,scale):
    """Joint sums of several measures over a common (possibly sparse) support."""
    j,_,v=rs.counts(g.r.region(cells,*scale),np.column_stack([w,t]))
    return j,v[:,0],v[:,1]


def align(groups,scale):
    data={k:ratios(*v,scale) for k,v in groups.items()}
    joint=np.unique(np.concatenate([c for c,w,t in data.values()]))
    wt=np.zeros((len(joint),len(data),2))
    for j,(c,w,t) in enumerate(data.values()):
        if len(c)<3 or np.any(w<=0.):
            raise ValueError('insufficient support')
        wt[np.searchsorted(joint,c),j]=np.stack([w,t],axis=1)
    return joint,wt[:,:,0],wt[:,:,1]


def contrasts(names,pairs):
    k=np.zeros((len(names),len(pairs)))
    for j,(a,b) in enumerate(pairs):
        k[names.index(a),j]=1.
        if b is not None:
            k[names.index(b),j]-=1.
    return k


def inference(groups,scale=(6,0),pairs=PAIRS,reps=m.REPS,signs=m.SIGNS):
    """Paired sky resamples with each population's own normalization."""
    names=list(groups)
    c,w,t=align(groups,scale)
    n=len(c)
    active=(w>0.)
    mass=w.sum(axis=0)
    sums=t.sum(axis=0)
    est=sums/mass
    k=contrasts(names,pairs)
    value=est@k
    loo=((sums-t)/(mass-w))@k
    err=np.sqrt(n-1.)*loo.std(axis=0)
    scores=((t-w*est)/mass)@k
    for j,(a,b) in enumerate(pairs):
        if b is None:
            scores[:,j]=t[:,names.index(a)]/mass[names.index(a)]
    rng=np.random.default_rng(rs.SEED)
    draws=[]
    for i in range(0,reps,1200):
        mult=rng.multinomial(n,np.full(n,1./n),size=min(reps-i,1200))
        denom=mult@w
        if np.any(denom<=0.):
            raise ValueError('empty bootstrap sample')
        draws.append(((mult@t)/denom)@k)
    perc=np.percentile(np.concatenate(draws),[.5,2.5,97.5,99.5],axis=0)
    rng=np.random.default_rng(rs.SEED+1)
    hits=np.zeros(len(pairs),int)
    tol=1.e-12*np.sum(abs(scores),axis=0)
    for i in range(0,signs,2000):
        flip=rng.integers(0,2,size=(min(signs-i,2000),n),dtype=np.int8)
        hits+=(abs((flip*2.-1.)@scores)>=abs(value)-tol).sum(axis=0)
    pval=(hits+1.)/(signs+1.)
    adj=rs.holm(pval)
    rows=[]
    for j,(a,b) in enumerate(pairs):
        h=names.index(a)
        y=names.index(b) if b else h
        i=active[:,h]
        l=active[:,y]
        rows.append(dict(width=scale[0],offset=scale[1],sample=a,reference=b or 'zero',
                  signed='numerator' if not b else 'influence',blocks=n,
                  occupied=i.sum(),ref_occupied=l.sum() if b else 0,
                  both=(i&l).sum() if b else 0,largest=(w[:,h]/mass[h]).max(),
                  value=value[j],se=err[j],lo_delete=loo[:,j].min(),hi_delete=loo[:,j].max(),
                  reps=reps,lo99=perc[0,j],lo95=perc[1,j],hi95=perc[2,j],hi99=perc[3,j],
                  signs=signs,p=pval[j],holm=adj[j]))
    return rows


def all_lrg(name,use,blocks,disk,ann,y):
    """Equal weights on all selected anchors, including intermediate companions."""
    i=np.flatnonzero(use)
    keep=np.stack([np.ones(len(i),bool),~disk[i],~ann[i],~(disk[i]|ann[i])],axis=1)
    _,_,v=rs.counts(blocks[i],np.stack([keep,keep*y[i,None]],axis=2))
    w,t=v[:,:,0],v[:,:,1]
    mass=w.sum(axis=0)
    if np.any(mass<=w.max(axis=0)):
        raise ValueError('insufficient survivors')
    mean=t.sum(axis=0)/mass
    loo=(t.sum(axis=0)-t)/(mass-w)
    contrast=np.eye(4).tolist()+[[0,1,-1,0]]
    return [dict(sample=name,stage=step,blocks=len(v),rows=len(i),
                value=k@mean,se=np.sqrt(len(v)-1.)*(loo@k).std())
            for step,k in zip(['all','D','A','joint','exchange'],contrast,strict=True)]

def distances(cluster,y,s,disk,ann):
    r=cluster.sep
    agree=cluster.dz<=.04
    core=r<=2.1
    return dict(distance=r,compatible=agree,core=core,inside5=r<=5.,
           cap_core=y*core,cap_outer=y*(~core),cap_nearz=y*agree,cap_farz=y*(~agree),
           mutual=s['central_flux']>0.,D_hit=disk,A_hit=ann,both=disk&ann)


def summary(name,cluster,y,s,disk,ann,group):
    fields=distances(cluster,y,s,disk,ann)
    h=group['all']
    v=np.column_stack(list(fields.values()))
    totals=g.extra(g.aggregates(group,v))
    out=[]
    for stage,t in totals.items():
        mu,se,_=rs.summarize(h.mass,t.mean(axis=1))
        for i,f in enumerate(fields):
            out.append(dict(sample=name,stage=stage,field=f,mean=mu[i],se=se[i]))
    return out


def counts(name,cl,frame,stage,subset,disk,ann):
    i=frame.row
    count=np.bincount(cl.row[i],.5*frame.weight)
    return dict(sample=name,stage=stage,anchors=subset.sum(),unique=np.unique(cl.row[subset]).size,
               centers=(count>0.).sum(),max_center=count.max()/count.sum(),
               singleton=((frame.overlap>0.)&(frame.sizes.min(axis=1)==1)).sum(),
               d_hit=disk[i].sum(),a_hit=ann[i].sum(),both_hit=(disk[i]&ann[i]).sum(),**frame.info())


def run():
    q,s,z,info=g.inputs()
    west,x,a,pair=proximity(q,s)
    disk,ann=p.flags(info)
    y=g.maps(z)
    del z,info
    cap=y[:,0,0]-y[:,0,1]
    blocks=rs.sky_blocks(q.ra.values,q.dec.values)
    out={k:[] for k in ['sample','map','distance','block','all','check']}
    print('west',west.sum(),'X-ray centers near ACT',(pair.sep<=5.).sum(),flush=True)
    data={}
    for name,use in regions(west,x,a,pair).items():
        cl=a if name.startswith('ACT_') else x
        h=m.design(q,s,use=use)
        group,t=g.compare(h,y,disk,ann)
        base=group['all']
        for step,frame in dict(original=h,**group).items():
            out['sample'].append(counts(name,cl,frame,step,use,disk,ann))
        out['map'].extend(dict(sample=name,**r) for r in g.profile(base,t))
        out['all'].extend(all_lrg(name,use,blocks,disk,ann,cap))
        out['distance'].extend(summary(name,cl,cap,s,disk,ann,group))
        value=t['exchange'][:,:,0,0].mean(axis=1)
        data[name]=base.cells,base.mass,value
        out['block'].extend(dict(sample=name,cell=c,mass=w,exchange=v)
              for c,w,v in zip(*data[name],strict=True))
        print(name,int(use.sum()),len(base.row),value.sum()/base.mass.sum(),flush=True)
        del h,group,base,t
    test={k:data[k] for k in ['X_in','X_only','X_out']}
    out['test']=inference(test)
    out['coarse']=[r for scale in COARSE for r in inference(test,scale)]
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for label,cl in [('X',x),('ACT',a)]:
        tests={'agree':(cl.sep<=WINDOW)&(cl.dz<=.04),'far_z':(cl.sep<=WINDOW)&(cl.dz>.04),
               'in5':cl.sep<=5.,'in15':cl.sep<=15.,'in20':cl.sep<=20.,
               'out20':cl.sep>20.,'core':cl.sep<=2.1,
               'ring':(cl.sep>2.1)&(cl.sep<=WINDOW)}
        for variant,keep in [*tests.items(),('all_in',cl.sep<=WINDOW)]:
            use=west&keep
            h=m.design(q,s,use=use)
            group,t=g.compare(h,y,disk,ann)
            base=group['all']
            for r in g.profile(base,t):
                if r['field']=='ap' and r['stage'] in ['all','exchange','D_change','A_change']:
                    out['check'].append(dict(catalog=label,variant=variant,
                        anchors=use.sum(),**base.info(),**r))
    for name,table in out.items():
        write(name,table)


if __name__=='__main__':
    run()
