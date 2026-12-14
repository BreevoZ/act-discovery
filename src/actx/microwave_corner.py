"""Z54. Count-weighted oriented gradients at shared corners and over trial positions."""
import numpy as np
import pandas as pd
from . import microwave_orientation as o

a,s,st=o.a,o.s,o.st
rs=o.rs
STATUS=['miss','hit','all']
T=a.m.MAPS.index('tsznull')
AXES=st.AXES


def components(tag,rotated=False):
    d=a.collect(tag)
    v=d['total'][...,1:]
    if rotated:
        v=v[...,::-1]*np.array([1.,-1.])
    return o.orient(d['group'],d['n'],np.moveaxis(v,-1,1))


def select(tab,status,trim=False):
    code,count,f=tab
    j={'miss':[0],'hit':[1],'all':[0,1]}[status]
    n=count[:,j,:,:2].sum(axis=1)
    g=f[:,j,:,:2].sum(axis=1)
    if trim:
        q=o.geometry(code)[3]
        n*=q[:,:,None]
        g*=o.b.expand(q,g)
    use=n.sum(axis=(1,2))>0.
    # One direction contributes +H and the other -H, with no rebalancing.
    return code[use],n[use],g[use,:,0]-g[use,:,1]


def statistic(out,tag,status,table,case):
    code,count,y=select(table,status,case=='trim')
    w=count.sum(axis=2)
    point,se,loo=st.estimates(w,y)
    main=case=='main' and status=='miss'
    base=dict(tag=tag,status=status,case=case,blocks=len(code))
    if main:
        z=y[:,:,1,:,T]
        draw=st.bootstrap(w,z,892741 if tag=='nvss' else 792741)
        score=(z/w.sum(axis=0)[None,:,None]).mean(axis=1)
        prob=rs.sign(score[:,[0,10]],s.SIGNS)
        for j,trial in enumerate([0,10]):
            lo,hi=np.percentile(draw[:,2,trial],[2.5,97.5])
            out['test'].append(dict(**base,trial=a.SHIFTS[trial],value=point[2,1,trial,T],
               se=se[2,1,trial,T],p=prob[j],lo95=lo,hi95=hi,signs=s.SIGNS,draws=len(draw)))
            for k,key in enumerate(code):
                out['blocks'].append(dict(tag=tag,block=key,trial=a.SHIFTS[trial],
                     n=w[k,0],fav0=count[k,0,0],fav1=count[k,1,0],west=z[k,0,trial],north=z[k,1,trial]))
    for j,key in enumerate(AXES):
        if case=='main' and j<2:
            fav,other=count[:,j].sum(axis=0)
            fraction=fav/(fav+other)
            x=(fav-count[:,j,0])/(fav+other-w[:,j])
            out['support'].append(dict(**base,axis=key,favored=fav,other=other,
                                  share=fraction,se=x.std()*np.sqrt(len(code)-1.)))
        for k,name in enumerate(a.m.MAPS):
            for r,radius in enumerate(a.RADII):
                if (not main) and radius!=2.:
                    continue
                v=point[j,r,:,k]
                e=se[j,r,:,k]
                z=loo[:,j,r,:,k]
                label=dict(**base,axis=key,radius=radius,map=name)
                n,x=st.roots(v)
                _,xx=st.roots(z)
                item=dict(**label,corner=v[0],corner_se=e[0],original=v[10],original_se=e[10],
                          change=v[0]-v[10],change_se=(z[:,0]-z[:,10]).std()*np.sqrt(len(code)-1.),
                          zeros=int(n),root=float(x),valid=np.isfinite(xx).sum())
                if n==1 and np.isfinite(xx).all():
                    item['root_se']=xx.std()*np.sqrt(len(code)-1.)
                if main and k==T and radius==2.:
                    times,loc=st.roots(draw[:,j])
                    item.update(unique=(times==1).sum(),absent=(times==0).sum(),multiple=(times>1).sum())
                out['positions'].append(item)
                if case=='main' and radius==2.:
                    for i,d in enumerate(a.SHIFTS):
                        out['curves'].append(dict(**label,trial=d,value=v[i],se=e[i]))


def run():
    out={k:[] for k in ['test','support','positions','curves','blocks']}
    for tag in a.q.r.rp.TAGS:
        table=components(tag)
        alt=components(tag,True)
        for status in STATUS:
            statistic(out,tag,status,table,'main')
            statistic(out,tag,status,table,'trim')
            statistic(out,tag,status,alt,'rotate')
    rows=out['test']
    if len(rows)!=4:
        raise ArithmeticError('primary family')
    for r,p in zip(rows,rs.holm([v['p'] for v in rows])):
        r['holm']=p
    for label,v in out.items():
        a.h.write('corner_'+label,v)
    print(pd.DataFrame(rows).to_string(index=False))
    print(pd.DataFrame(out['support']).round(4).to_string(index=False))


if __name__=='__main__':
    run()
