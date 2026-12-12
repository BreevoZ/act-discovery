"""V3b. Paired optical rankings by separation, overlap and geographic subdivision."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from .trace_analysis import load,table,mask,SAMPLES,units,OUT
from .trace_local import products,cluster_se
from .matched_literal import direct_pairs
from .balance import build,joint
from .measure import sky_blocks
from .geometry import ARCMIN


def circle(d,r,s):
    """Planar disk overlap for a heuristic tracer-window check, in square arcminutes."""
    d=np.atleast_1d(np.asarray(d,dtype=float))
    out=np.zeros_like(d)
    out[d<=abs(r-s)]=np.pi*min(r,s)**2
    k=(d<r+s)&(d>abs(r-s))
    x=d[k]
    a=np.arccos(np.clip((x*x+r*r-s*s)/(2*x*r),-1.,1.))
    b=np.arccos(np.clip((x*x+s*s-r*r)/(2*x*s),-1.,1.))
    out[k]=r*r*a+s*s*b-r*x*np.sin(a)
    return out


def overlap(d,a,b,low=8.,high=30.):
    area=circle(d,high,high)+circle(d,low,low)-2*circle(d,low,high)
    angle=area/(np.pi*(high**2-low**2))
    weights=np.zeros_like(d,dtype=float)
    for p,q in [(-.05,-.01),(.01,.05)]:
        for u,v in [(-.05,-.01),(.01,.05)]:
            lo=np.maximum(a+p*(1+a),b+u*(1+b))
            hi=np.minimum(a+q*(1+a),b+v*(1+b))
            weights+=np.maximum(0.,hi-lo)
    return angle,angle*weights/(.08*np.sqrt((1+a)*(1+b)))


def distance(a,i,j):
    x,y=np.deg2rad(a.ra.values),np.deg2rad(a.dec.values)
    return angular_separation(x[i],y[i],x[j],y[j])/ARCMIN


def subdivision(a,n,dy=0.,dx=0.):
    row=(a.dec.values+90.)/6.
    mid=(np.floor(row)+.5)*6.-90.
    cols=np.maximum(1,np.rint(60*np.cos(np.deg2rad(mid))))
    col=(a.ra.values%360)*cols/360.
    x=np.floor((col%1)*n+dx).astype(int)
    y=np.floor((row%1)*n+dy).astype(int)
    return x+(n+1)*y


def choose(a):
    pos=direct_pairs(a.assign(mass=a.logM.values))
    d=distance(a,*pos[:2])
    yield 'base',0,0,0,pos
    for l,h in [(0,30),(0,60),(30,60),(60,90),(90,120),(120,180),(180,240),
                (240,360),(360,700),(60,700),(120,700),(240,700)]:
        k=(d>=l)&(d<h)
        yield f'{l}_{h}',0,0,0,tuple(p[k] for p in pos)
    for n in [2,3,6]:
        for x in [0.,.25,.5,.75]:
            for y in [0.,.25,.5,.75]:
                code=a.source.values+10*subdivision(a,n,y,x)
                pos=direct_pairs(a.assign(mass=a.logM.values,source=code))
                yield f'grid{n}',n,x,y,pos


def wider(a,blocks,width):
    # Map each observed cell to the larger block containing its approximate center.
    ids=blocks//1000
    lat=(ids+.5)*6.-90.
    nlon=np.maximum(1,np.rint(60*np.cos(np.deg2rad(lat))))
    ra=((blocks%1000)+.5)*360./nlon
    return sky_blocks(ra,lat,width)


def run(a,x,ratio,name):
    k=mask(a,name)
    q=a[k].reset_index(drop=True)
    G,W=units(x[k],ratio)
    H,T=units(x[k],ratio,window='remote')
    m,den=products(x[k],ratio,[('field','far')],['separated'])
    vals=pd.DataFrame(dict(logM=q.logM,galaxies=G-W,background=W,remote=H-T,
                           compensated=m.values[:,0]))
    frames=[]
    results=[]
    for tag,n,h,v,pos in choose(q):
        i,j,w=pos
        if len(i)<250:
            print('too sparse',name,tag,len(i),flush=True)
            continue
        d=build(q,'logM',positions=pos)
        r=d.evaluate(vals)
        results.append(r)
        theta=distance(q,i,j)
        ang,vol=overlap(theta,q.ref.values[i],q.ref.values[j])
        rg=(G-W)[i]-(G-W)[j]
        om=q.logM.values[i]-q.logM.values[j]
        frames.append(dict(cohort=name,variant=tag,parts=n,x=h,y=v,pairs=len(i),
                 support=d.meta['support'],ess=d.meta['pair_ess'],max_weight=d.u.max(),
                 angle=d.u@theta,angular_overlap=d.u@ang,volume_overlap=d.u@vol,
                 g_variance=d.u@(rg**2),m_variance=d.u@(om**2)))
    M,S,cells=joint(results,list(vals))
    v=cluster_se(S)
    delta=M-M[:,0:1]
    se=cluster_se(S-S[:,:,0:1])
    for i,key in enumerate(vals):
        for j,row in enumerate(frames):
            row.update({key:M[i,j],key+'_se':v[i,j]})
    for j,row in enumerate(frames):
        row.update(delta=delta[1,j],delta_se=se[1,j],relative_variance=row['g_variance']/frames[0]['g_variance'],
                   per_dex=M[1,j]/M[0,j])
    # Scores for whole original regions, aggregated into larger groups for sensitivity.
    rng=np.random.default_rng(631172)
    rows=[]
    for width in [6.,12.,18.,24.,30.]:
        g=wider(q,cells,width)
        b,j=np.unique(g,return_inverse=True)
        H=np.zeros((len(b),S.shape[2]))
        np.add.at(H,j,S[:,1,:])
        G=np.zeros((len(b),S.shape[2]))
        for i,f in enumerate(results):
            np.add.at(G[:,i],np.searchsorted(b,g[np.searchsorted(cells,f.block)]),f.totals)
        np.testing.assert_allclose(G.sum(axis=0),1.,atol=1.e-10)
        V=cluster_se(H)
        # Cluster bootstrap of the estimating contributions, linearized for the fitted tilt.
        # A score bootstrap keeps the support graph fixed, with no denominator rescaling.
        draws=10000
        sims=rng.multinomial(len(b),np.ones(len(b))/len(b),size=draws)@H
        for num,item in enumerate(frames):
            if item['x']!=0 or item['y']!=0:
                continue
            u=sims[:,num]+item['galaxies']
            lo,hi=np.quantile(u,[.025,.975])
            rows.append(dict(cohort=name,variant=item['variant'],width=width,cells=(G[:,num]>0).sum(),
                             value=item['galaxies'],se=V[num],boot_draws=draws,boot_lo=lo,boot_hi=hi,
                             boot_se=u.std(ddof=1),max_weight=G[:,num].max()))
    return frames,rows


def main():
    a=table()
    x,ratio=load(a)
    all_rows=[]
    all_checks=[]
    for name in SAMPLES:
        r,c=run(a,x,ratio,name)
        all_rows+=r
        all_checks+=c
        print(name,pd.DataFrame(r).groupby('variant').galaxies.agg(['mean','min','max']).round(3).to_string(),flush=True)
    pd.DataFrame(all_rows).to_csv(OUT/'trace_distance.csv',index=False,float_format='%.12g')
    pd.DataFrame(all_checks).to_csv(OUT/'trace_blocks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
