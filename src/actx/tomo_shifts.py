"""V5c. Longitude displacements and circular averages of the signed ACT prediction."""
from time import monotonic
import numpy as np
import pandas as pd
from .tomo_maps import (read,convergence,catalog,signed,mask_values,window,loc,modes,beam,coefficients,
                        longbands,CAP,NZ,synth,covered,keep,FOLDER,atomic)
from .tomo_analysis import TARGETS,sample,prepared,calibrations,predict,summary,OUT
from .scale_analysis import envelope
from .scale_cov import design
from .trace_distance import wider
from .trace_local import cluster_se
from .matched_rank import add

DISTANCES=np.array([0.,.25,.5,1.,2.,4.,6.,10.])
OFFSETS=np.r_[-DISTANCES[:0:-1],DISTANCES]
FILE=FOLDER/'shifts.npz'


def ringfilters(deltas,cap):
    x=np.cos(np.deg2rad(deltas))
    p=np.empty((len(x),cap+1))
    p[:,0]=1.
    p[:,1]=x
    for l in range(1,cap):
        p[:,l+1]=((2.*l+1.)*x*p[:,l]-l*p[:,l-1])/(l+1.)
    return p


def fields(a):
    start=monotonic()
    u=a[a.test].reset_index(drop=True)
    n=len(u)
    x=(u.ra.values[:,None]+OFFSETS[None,:]).ravel()%360.
    dec=np.repeat(u.dec.values,len(OFFSETS))
    where=loc(x,dec)
    centers=loc(u.ra.values,u.dec.values)
    data=catalog()
    coverage=covered(pd.DataFrame(dict(ra=x,dec=dec)),data)
    good=(mask_values('baseline',x,dec)[0]>.99)&keep(coverage)
    good=good.reshape(n,-1)
    assert good[:,len(DISTANCES)-1].all()
    print('Sufficient coverage',good.sum(axis=0),round(monotonic()-start,1),flush=True)
    z,w,info=signed(data)
    ell=modes(CAP)[0]
    filt=longbands().sum(axis=0)
    circles=ringfilters(DISTANCES,CAP)
    matched=np.zeros((n,len(OFFSETS),NZ+1))
    ring=np.zeros((n,len(DISTANCES),NZ+1))
    for j in range(NZ+1):
        if j<NZ:
            k=(z==j)&(w!=0.)
            b=window(w[k],loc(data[k,0],data[k,1]),CAP)*beam(ell)
        else:
            b=coefficients('baseline',CAP)[1]
        c=b*filt[ell]
        matched[:,:,j]=synth(c,where,CAP).reshape(n,-1)
        for i,h in enumerate(circles):
            ring[:,i,j]=synth(c*h[ell],centers,CAP)
        print('Completed',j,round(monotonic()-start,1),flush=True)
    atomic(FILE,ids=u.id.values,x=matched,circ=ring,guard=good,offsets=OFFSETS)


def expanded(P):
    union=np.unique(np.concatenate([f.blocks for f in P]))
    x=np.zeros((len(union),len(P),3))
    h=np.zeros((len(P),3))
    for i,f in enumerate(P):
        j=[f.index(k) for k in ['actual','predicted','residual']]
        x[np.searchsorted(union,f.blocks),i,:]=f.scores[:,j]
        h[i]=f.values[j]
    return union,x,h


def run():
    a,b,u=read()
    fields(a)
    X,y,covered,train,diff=prepared(a,u)
    cal=calibrations(u,X,y,False,train,diff)
    use=a.test.values
    c=a[use].reset_index(drop=True)
    with np.load(FILE) as z:
        np.testing.assert_equal(z['ids'],c.id.values)
        shifted,ring,guard=z['x'],z['circ'],z['guard']
        np.testing.assert_equal(z['offsets'],OFFSETS)
    zero=np.column_stack([X[:len(a)][use],y[:len(a)][use]])
    np.testing.assert_allclose(shifted[:,len(DISTANCES)-1],zero,atol=1.e-8)
    np.testing.assert_allclose(ring[:,0],zero,atol=1.e-8)
    rows=[]
    scale=[]
    for label in TARGETS:
        base=sample(c,label)
        for order in ['M_at_B','M']:
            for key in ['shift','covered','ring']:
                pred=[]
                count=[]
                values=ring if key=='ring' else shifted
                for j in range(values.shape[1]):
                    ok=base&guard[:,j] if key=='covered' else base
                    t=c[ok].reset_index(drop=True)
                    d=design(t,order)
                    r=values[ok,j,:]
                    f=predict(cal,d,t,r[:,:NZ],r[:,NZ])
                    pred.append(f)
                    count.append(len(t))
                delta=DISTANCES if key=='ring' else OFFSETS
                g,s,m=expanded(pred)
                sd=cluster_se(s)
                for j,field in enumerate(['actual','predicted','residual']):
                    crit=envelope(s[:,:,j],74821)
                    base_info=dict(cohort=label,ordering=order,kind=key,field=field)
                    for i,v in enumerate(delta):
                        rows.append(dict(**base_info,delta=v,n=count[i],blocks=len(g),
                              estimate=m[i,j],se=sd[i,j],t=m[i,j]/sd[i,j],
                              critical=crit,lo=m[i,j]-crit*sd[i,j],hi=m[i,j]+crit*sd[i,j]))
                    if key!='shift':
                        continue
                    for width in [6.,12.,18.,24.,30.]:
                        b0=wider(c,g,width)
                        z,z0=np.unique(b0,return_inverse=True)
                        score=add(z0,s[:,:,j],len(z))
                        mids=delta==0.
                        far=abs(delta)>=2.
                        v=np.array([m[mids,j].item(),m[far,j].mean()])
                        y0=np.column_stack([score[:,mids],score[:,far].mean(axis=1)])
                        h=cluster_se(y0)
                        scale.append(dict(**base_info,width=width,blocks=len(z),value=v[0],se=h[0],
                                  outer=v[1],outer_se=h[1],difference=v[0]-v[1],
                                  difference_se=cluster_se(y0[:,0]-y0[:,1])))
                print(label,order,key,'done',flush=True)
    pd.DataFrame(rows).to_csv(OUT/'tomo_shifts.csv',index=False,float_format='%.12g')
    pd.DataFrame(scale).to_csv(OUT/'tomo_blocks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
