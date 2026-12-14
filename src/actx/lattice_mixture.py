"""Z46c. Falsify a uniform population plus a separable grid modulation."""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from . import lattice_classes as lc
from .measure import sky_blocks,held_out

write=lc.a.write
KEYS=['fx','fy','qx','qy','zz','zq','qz','qq','fraction',
      'px0','px1','px2','py0','py1','py2','res_zq','res_qz','res_qq']


def frame():
    s=lc.x.collect(read_only=True)[0]
    yy,xx,group=lc.c.classify(s)
    ok=group=='single'
    ra,dec=lc.x.coordinates(yy[ok],xx[ok])
    lon,lat,west=lc.c.region(ra,dec)
    east=(lon>.5)&(lon<179.5)&(abs(lat)>20.)
    eligible=(s['inside'][ok]==s['count'][ok])&(s['second'][ok]==0)
    t=pd.DataFrame(dict(x=xx[ok].astype(int),y=yy[ok].astype(int),ra=ra,dec=dec,west=west,east=east,
                 eligible=eligible,outside=s['inside'][ok]==0,clear=s['second'][ok]==0))
    if (t.x.values!=xx[ok]).any() or (t.y.values!=yy[ok]).any():
        raise ValueError('noninteger')
    return t


def labels(t):
    sx,sy=lc.orient(t.ra.values,t.dec.values)
    return (1+(t.x.values-1)*sx)%3,(1+(t.y.values-1)*sy)%3


def moments(x,y):
    zx,zy=lc.Z[x],lc.Z[y]
    qx,qy=lc.V[x],lc.V[y]
    return np.column_stack([np.ones(len(x)),zx,zy,qx,qy,zx*zy,zx*qy,qx*zy,qx*qy])


def marginal(z,q):
    # Solve P0+P2=2(1+z)/3 and P0-P2=q.
    return [(1.+z)/3.+.5*q,(1.-2.*z)/3.,(1.+z)/3.-.5*q]


def model(total):
    raw=total[...,1:]/total[...,:1]
    a,b,c,d,e,h,i,j=np.moveaxis(raw,-1,0)
    if np.any((a<=0.)|(b<=0.)|(e<=0.)):
        raise ArithmeticError('moment or cross moment not positive')
    f=a*b/e
    px=marginal(a/f,c/f)
    py=marginal(b/f,d/f)
    return np.concatenate([raw,np.stack([f,*px,*py,h-a*d/f,i-c*b/f,j-c*d/f],axis=-1)],axis=-1)


def fit(out,t,group,width=6.,offset=0.):
    x,y=labels(t)
    u=moments(x,y)
    b,j=np.unique(sky_blocks(t.ra.values,t.dec.values,width,offset),return_inverse=True)
    sums=np.zeros((len(b),u.shape[1]))
    np.add.at(sums,j,u)
    target=model(sums.sum(axis=0))
    loo=model(sums.sum(axis=0)-sums)
    delta=loo-loo.mean(axis=0)
    cov=delta.T@delta*((len(b)-1.)/len(b))
    stat=target[-3:]@np.linalg.solve(cov[-3:,-3:],target[-3:])
    se=np.sqrt(np.diag(cov))
    p=target[9:12]
    q=target[12:15]
    f=target[8]
    ok=(target[8:15]>=0.).all() and (target[8:15]<=1.).all()
    base=dict(group=group,fields=len(t),blocks=len(b),width=width,offset=offset)
    out['mixture'].append(dict(**base,**dict(zip(KEYS,target)),
      **dict(zip(('se_'+k for k in KEYS),se)),valid=int(ok),chi2=stat,tail=chi2.sf(stat,3)))
    if (width,offset)!=(6.,0.):
        return
    table=lc.a.counts(x,y)
    pred=len(t)*((1.-f)/9.+f*np.outer(q,p))
    for v in range(3):
        for k in range(3):
            out['mixture_cells'].append(dict(group=group,x=k,y=v,total=table[v,k],
                 predicted=pred[v,k],residual=table[v,k]-pred[v,k],
                 baseline=len(t)*(1.-f)/9.,fraction=1.-len(t)*(1.-f)/(9.*pred[v,k])))


def profile(x,size):
    """Maximize the oriented imbalance with one reversal between full cells."""
    if (x<0).any() or (x>=size).any() or size%3:
        raise ValueError('domain')
    signed=np.bincount(x//3,weights=lc.V[x%3],minlength=size//3)
    totals=np.bincount(x//3,minlength=len(signed))
    score=signed.sum()-2.*np.r_[0.,signed.cumsum()]
    amount=np.r_[0,totals.cumsum()]
    return 3*np.arange(len(score)),score,amount


def changes(out,t):
    cell=sky_blocks(t.ra.values,t.dec.values)
    keep=held_out(cell)
    for key,size,base,pivot,step in [('x',43200,21600,20400,1200),('y',10320,7560,6960,240)]:
        x=t[key].values
        fixed=lc.V[x%3]*lc.orient(t.ra.values,t.dec.values)[key=='y']
        deg=lambda u:(u-base)/(-120. if key=='x' else 120.)
        ranges=[('all',np.ones(len(t),bool)),('half1',keep),('half2',~keep)]
        other=t.y.values if key=='x' else t.x.values
        # Divide the *other* coordinate to avoid bounding the search domain.
        for i,k in enumerate(np.array_split(np.argsort(other,kind='stable'),4)):
            hit=np.zeros(len(t),bool)
            hit[k]=True
            ranges.append(('orthogonal'+str(i),hit))
        for tag,test in ranges:
            idx,val,n=profile(x[test],size)
            k=np.argmax(val)
            ties=np.flatnonzero(val==val[k])
            if n[k]<300 or test.sum()-n[k]<300:
                raise ValueError('edge')
            held=~test if tag!='all' else test
            score=profile(x[held],size)[1]
            out['steps'].append(dict(axis=key,part=tag,fields=test.sum(),pivot=pivot,position=idx[k],
                         first=idx[ties[0]],last=idx[ties[-1]],angle=deg(idx[k]),
                         mean=val[k]/test.sum(),fixed=fixed[test].mean(),
                         checking=held.sum(),applied=score[k]/held.sum(),reference=fixed[held].mean()))
            if tag!='all':
                continue
            for lo in range(0,size,step):
                hit=(x>=lo)&(x<lo+step)
                if hit.sum()<30:
                    continue
                b,j=np.unique(cell[hit],return_inverse=True)
                obs=np.bincount(x[hit]%3,minlength=3)
                weight=np.bincount(j,weights=lc.V[x[hit]%3])
                n=np.bincount(j)
                loo=(weight.sum()-weight)/(n.sum()-n)
                out['stripes'].append(dict(axis=key,lo=lo,angle=deg(lo+step/2.),
                       fields=n.sum(),blocks=len(n),r0=obs[0],r1=obs[1],r2=obs[2],
                       imbalance=weight.sum()/n.sum(),se=lc.m.jack(None,loo)))


def run():
    t=frame()
    out={k:[] for k in ['mixture','mixture_cells','steps','stripes']}
    changes(out,t)
    sx,sy=lc.orient(t.ra.values,t.dec.values)
    selection={'all':np.ones(len(t),bool),'eligible':t.eligible,'outside':t.outside,
          'west':t.eligible&t.west,'east':t.eligible&t.east,'clear':t.clear}
    for j in range(4):
        selection['sector'+str(j)]=(sx==2*(j%2)-1)&(sy==2*(j//2)-1)
    for key,ok in selection.items():
        for width,offset in ([(6.,0.),(6.,3.),(12.,0.),(18.,9.)] if key in ['all','eligible'] else [(6.,0.)]):
            fit(out,t[ok],key,width,offset)
    for key,v in out.items():
        write(key,pd.DataFrame(v))
    print(pd.DataFrame(out['mixture'])[['group','width','fraction','se_fraction','px1','py1','valid','chi2','tail']])
    print(pd.DataFrame(out['steps'])[['axis','part','angle','mean','applied','reference']])


if __name__=='__main__':
    run()
