"""Z67c. Simultaneous sign coverage with aligned, shifted and continuous noise."""
import numpy as np
from . import radio_hull as h,radio_envelope_calibration as v

p,c,b=h.p,v.c,v.b
SIZE=2**14
SKIES=512
SHIFTS=np.array([0.,1.,2.])[:,None]*c.SIGNAL
GRIDS=[p.SCALE,(24,12),(24,0),(18,9),(12,6),(12,0)]
MODELS=[a for a in v.MODELS if a[0] in
       ['independent','shared15','shared40','shift','wide','large','skew']]
MODELS.extend([('smooth12',.15,(12,0),.5),('smooth30',.15,(30,0),.5)])


def smooth(k,rho,width):
    """Cell-center Gaussian kernel in chord distance, with an independent part."""
    dec=(k//1000+.5)*6.-90.
    div=np.maximum(1,np.rint(np.cos(np.deg2rad(dec))*60.))
    ra=(k%1000+.5)*360./div
    x=h.r.s.o.rb.xyz(ra,dec)
    dot=np.clip(x@x.T,-1.,1.)
    cov=rho*np.exp((dot-1.)/np.deg2rad(width)**2)
    return np.linalg.cholesky(cov+(1.-rho)*np.eye(len(k)))


def single(m,y,direction,remain,rng,size=SIZE):
    """Stop evaluating a tail after it exceeds the permitted number of signs."""
    if 2**len(m)<=size:
        raise ValueError('simulation requires MC')
    q=int(np.floor(size*.025/p.P))
    flips=rng.integers(0,2,size=(size-1,len(m)),dtype=np.uint8)
    hits=np.ones_like(direction,int)  # added unflipped pattern
    data=np.column_stack([m,np.zeros(len(m)),y])
    use=remain.copy()
    j=0
    for stop in [256,2048,size-1]:
        if not use.any():
            break
        a,diff=np.nonzero(use)
        g=flips[j:stop].astype(float)@data
        x=g[:,1+p.J[diff]]-g[:,1+p.I[diff]]+g[:,:1]*SHIFTS[a,diff]
        hits[a,diff]+=np.count_nonzero(x*direction[a,diff]<=0.,axis=0)
        use&=hits<=q
        j=stop
    return use


def trial(m,y,designs,rng,size=SIZE):
    direction=np.sign(v.contrast(y.sum(axis=0,keepdims=True))/m.sum()+SHIFTS)
    flag=(direction!=0.)
    checks=[]
    for j,(a,n) in enumerate(designs):
        if flag.any():
            flag=single(n,a@y,direction,flag,rng,size)
        if j in [0,len(designs)-1]:
            checks.append(b.errors(flag&(direction>0.),flag&(direction<0.),11))
    return np.array(checks)


def run():
    tag='nvss_bright'
    k,m,x=next(t for name,cut,t in p.data() if name==tag and cut=='paired')
    u=b.residual(m,x)/np.sqrt(m[:,None])
    metric=np.linalg.cholesky(u.T@u/len(m))
    designs=[]
    for scale in GRIDS:
        a=p.d.grouping(p.group(k,scale))
        designs.append((a,a@m))
    rows=[]
    for j,(name,rho,scale,power) in enumerate(MODELS):
        rng=np.random.default_rng(61602+j)
        signs=np.random.default_rng(51180+j)
        parent=np.unique(p.group(k,scale),return_inverse=True)[1]
        root=smooth(k,rho,scale[0]) if name.startswith('smooth') else None
        res=[]
        for start in range(0,SKIES,32):
            n=min(SKIES-start,32)
            if root is None:
                y=c.draws(rng,n,m,metric,parent,name,rho,power)
            else:
                y=root@rng.normal(size=(n,len(k),10))@metric.T
            for trial_data in y:
                res.append(trial(m,trial_data*np.sqrt(m[:,None]),designs,signs))
        for method,hits in zip(['fixed','grids'],np.stack(res,axis=1),strict=True):
            for a,part in zip([0.,1.,2.],hits.transpose(1,0,2),strict=True):
                rows.append(dict(**c.record(tag,name,method,a,part),size=SIZE))
        print(name,rows[-6]['any_n'],rows[-3]['any_n'],rows[-1]['trough_n'],flush=True)
    h.write('sim',rows)


if __name__=='__main__':
    run()
