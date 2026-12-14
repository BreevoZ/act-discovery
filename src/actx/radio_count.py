"""Z64. Conditional radio response and its low-order count expansion."""
import numpy as np
import pandas as pd
from . import radio_uniform as u
from .compact import write_csv

a,b,d,rs,g=u.a,u.b,u.d,u.rs,u.g
REGIONS=['D','A','joint']
GRID=[.25,.5,.75,1.]
NAMES=['thin25','thin50','thin75','empty']


def write(key,rows):
    write_csv(b.o.ROOT/'results'/('radio_count_'+key+'.csv'),pd.DataFrame(rows))


def divide(x):
    if (x[...,0]<=0.).any():
        raise ValueError('empty conditioning event')
    return x[...,1:]/x[...,:1]


def series(t):
    """Input ends in (count function, 1 + number of maps)."""
    raw=t/t[...,0:1,:1]
    average=raw[...,0,1:]
    weight=raw[...,:5,0]
    cov=raw[...,:5,1:]-weight[...,None]*average[...,None,:]
    c=[]
    for k in range(1,5):
        z=(-1.)**k*cov[...,k,:]
        for j in range(1,k):
            z=z-(-1.)**j*weight[...,j,None]*c[k-j-1]
        c.append(z)
    return average,raw,weight,np.stack(c,axis=-2)


def response(t):
    mu,raw,w,c=series(t)
    results={}
    for rate,field in zip(GRID,NAMES,strict=True):
        measured=divide(raw[...,a.MOM.index(field),:])-mu
        z={'delta':measured}
        est=np.zeros_like(measured)
        for i in range(4):
            inc=c[...,i,:]*rate**(i+1)
            est+=inc
            z['term'+str(i+1)]=inc
            z['res'+str(i+1)]=measured-est
        results[rate]=z
    # Split the full first-order error into the normalization and excess-count terms.
    zero=raw[...,a.MOM.index('empty'),:]
    p0=zero[...,:1]
    extra=raw[...,1,:]-raw[...,0,:]+zero
    normalization=(1.-p0)*c[...,0,:]/p0
    excess=(extra[...,1:]-extra[...,:1]*mu)/p0
    full=results[1.]
    np.testing.assert_allclose(normalization+excess,full['res1'],atol=1.e-11,rtol=1.e-11)
    full.update(normalization=normalization,excess=excess)
    return results


def occupancy(t):
    mu,raw,w,c=series(t)
    mean=w[...,1]
    var=mean+2.*w[...,2]-mean**2
    p0,p1,p2=np.moveaxis(raw[...,5:8,0],-1,0)
    return mean,var,p0,p1,p2


def adjusted(t):
    mu,raw,w,c=series(t)
    mean,var,p0,p1,p2=occupancy(t)
    if np.any(mean<=0.) or np.any(var<=0.) or np.any(p0*p1<=0.):
        raise ValueError('count support')
    base=divide(raw[...,5,:])
    slope=divide(raw[...,6,:])-base
    first=c[...,0,:]
    tilt=first*(mean/var)[...,None]
    delta=base-mu
    singleton=-slope*mean[...,None]
    over=raw[...,7,1:]-p2[...,None]*(base+2.*slope)
    return dict(delta=delta,linear=first,adjusted=tilt,singleton=singleton,
          res1=delta-first,dispersion=tilt-first,res_adjust=delta-tilt,res_single=delta-singleton,
          two_extra=over,many_extra=singleton-delta-over)

def components(v):
    """One geography. Include the union additivity check."""
    return np.concatenate([v,v[:,2:3]-v[:,:2].sum(axis=1,keepdims=True)],axis=1)


def measure(keys,weight,table,labels,detail=False):
    h=np.stack([components(v) for v in table.values()],axis=2)
    cells,w,t=u.frame(keys,weight,h)
    m,se,loo=rs.summarize(w,t)
    rows=[]
    for j,reg in enumerate([*REGIONS,'interaction']):
        for l,term in enumerate(table):
            for i,name in enumerate(d.MAPS):
                if i and not detail:
                    continue
                rows.append(dict(**labels,region=reg,term=term,map=name,mass=w.sum(),
                         blocks=len(cells),value=m[j,l,i],se=se[j,l,i],
                         low=loo[:,j,l,i].min(),high=loo[:,j,l,i].max()))
    return rows,(cells,w,t)


def inference(data,width=6,offset=0):
    rows=[]
    for name,(cells,w,x) in data.items():
        b,_,tot=rs.counts(g.r.region(cells,width,offset),np.column_stack([w,x]))
        weight,field=tot[:,0],tot[:,1:]
        mu,se,loo=rs.summarize(weight,field)
        boot=rs.bootstrap(weight,field,n=g.m.REPS)
        ci=np.percentile(boot,[.5,2.5,97.5,99.5],axis=0)
        prob=rs.sign(field/np.maximum(1.e-12,np.linalg.norm(field,axis=0)),n=g.m.SIGNS)
        for i,reg in enumerate(REGIONS[:2]):
            rows.append(dict(area=name,width=width,offset=offset,region=reg,blocks=len(b),
                     mass=weight.sum(),largest=weight.max()/weight.sum(),value=mu[i],se=se[i],
                     lo_delete=loo[:,i].min(),hi_delete=loo[:,i].max(),reps=g.m.REPS,
                     lo99=ci[0,i],lo95=ci[1,i],hi95=ci[2,i],hi99=ci[3,i],
                     signs=g.m.SIGNS,p=prob[i]))
    adj=rs.holm([q['p'] for q in rows])
    return [dict(**q,holm=p) for q,p in zip(rows,adj,strict=True)]


def distribution(k,w,t,name,radius):
    mean,var,p0,p1,p2=occupancy(t)
    rows=[]
    for j,reg in enumerate(REGIONS):
        def avg(x):
            return np.average(x[:,j],weights=w)
        where=p2[:,j]>0.
        if where.sum()<3:
            raise ValueError('too few bins')
        q=t[where,j]
        delta=divide(q[:,7])-2.*divide(q[:,6])+divide(q[:,5])
        # Weight interpretable double-hit extrapolations by the number of two-hit sites.
        count=q[:,7,0]
        cell,v,tot=u.frame(k[where],count,delta)
        effect,se,lo=rs.summarize(v,tot)
        rows.append(dict(area=name,radius=radius,region=reg,positions=w.sum(),
                mean=avg(mean),variance=avg(var),Fano=avg(var/mean),p0=avg(p0),p1=avg(p1),p2=avg(p2),
                three_plus=avg(1.-p0-p1-p2),double_mass=count.sum(),double_strata=where.sum(),
                double_excess=effect[0],se=se[0]))
    return rows

def study(name,out,data):
    key,keep,pairs=u.split(a.assemble(name))
    x=pairs['moments'][keep]
    cuts=pairs['cuts'][keep].sum(axis=1)
    k=key[keep]
    weight=cuts[:,1,0,0]
    for j,radius in enumerate(d.RADII):
        t=x[:,:,j]
        summed=t.sum(axis=1)
        stats=response(summed)
        known=u.convert(cuts[:,j])[:,4:7,:,0]
        np.testing.assert_allclose(stats[1.]['delta'],known,rtol=1.e-10,atol=1.e-10)
        sums=stats[1.]['term1']
        np.testing.assert_allclose(sums[:,2],sums[:,:2].sum(axis=1),atol=1.e-10)
        base=dict(area=name,radius=radius)
        for rate,v in stats.items():
            rows,obs=measure(k,weight,v,dict(**base,rate=rate),rate==1.)
            out['series'].extend(rows)
            if rate==1. and j==d.MAIN:
                c,w,y=obs
                data['linear'][name]=c,w,y[:,:2,list(v).index('res1'),0]
        mean,var,p0,p1,p2=occupancy(t)
        eligible=((mean>0.)&(var>0.)&(p0>0.)&(p1>0.)).all(axis=(1,2))
        q=eligible
        v=adjusted(summed[q])
        rows,obs=measure(k[q],weight[q],v,base,j==d.MAIN)
        out['adjusted'].extend(rows)
        out['distribution'].extend(distribution(k[q],weight[q],summed[q],name,radius))
        if j!=d.MAIN:
            continue
        c,w,y=obs
        data['adjusted'][name]=c,w,y[:,:2,list(v).index('res_adjust'),0]
        variants=[('first',q,0),('second',q,1)]
        if name=='south':
            variants.extend((label,q&(k%4==z),None) for z,label in enumerate(['deep','middle','strip']))
        for tag,i,half in variants:
            values=adjusted(summed[i] if half is None else t[i,half])
            out['check'].extend(measure(k[i],weight[i],values,dict(**base,variant=tag))[0])


def run():
    out={k:[] for k in ['series','adjusted','distribution','check','test','coarse','block']}
    data={'linear':{},'adjusted':{}}
    for name in b.AREAS:
        study(name,out,data)
    for family,v in data.items():
        out['test'].extend(dict(family=family,**s) for s in inference(v))
        for width,off in u.COARSE:
            out['coarse'].extend(dict(family=family,**s) for s in inference(v,width,off))
        for name,(key,w,y) in v.items():
            out['block'].extend(dict(family=family,area=name,cell=j,weight=a0,D=t[0],A=t[1])
                     for j,a0,t in zip(key,w,y,strict=True))
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for k,rows in out.items():
        write(k,rows)


if __name__=='__main__':
    run()
