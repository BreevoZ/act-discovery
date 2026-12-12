"""Selection switches. Deterministic integration of contaminated boundaries and clustered toys."""
from time import monotonic
import numpy as np
import pandas as pd
from numpy.polynomial.legendre import leggauss
from scipy.stats import t
from .radial_filter import kernel
from .pivotal_analysis import OUT

# Latent classes of an optical candidate / galaxy pair just outside the edge.
# Stable nonmember, two kinds of survivors, count crossing, richness crossing,
# both, reject, duplicate-removal loss. Mass, count and signal are toy values.
P=np.array([.17,.15,.24,.10,.07,.03,.24,.0])
N=np.array([7,6,10,5,7,5,4,9])
R=np.array([16.,14.,24.,12.,8.,9.,6.,23.])
Y=np.array([1.,1.,2.,.7,.55,.4,.2,2.8])
ADD=np.array([0,1,1,1,1,1,1,1])
GAIN=np.array([0.,3.,4.,3.,4.,3.,3.,3.])
LOSS=np.arange(len(P))==7
# Small smooth positional dependencies of intensity and the mark.
SLOPE=np.array([.8,.5,-.6,-1.2,.3,-.2,0.,.6])


def sample(inside):
    n=N+ADD*inside
    r=R+GAIN*inside
    return (n>=6)&(r>=10.)&~(LOSS&inside),n,r


I,Ni,Ri=sample(True)
O,No,Ro=sample(False)


def probabilities(variant):
    p=P.copy()
    if variant=='one_count':
        p[[4,5]]=0.
    elif variant=='demote':
        p[-1]=.08
    elif variant=='cancel':
        p[-1]=p[I&~O].sum()
    elif variant=='weak':
        p[I&~O]*=.2
    elif variant=='none':
        p[I&~O]=0.
    return p/p.sum()


def true(p,y=Y):
    plus=I&~O
    minus=O&~I
    net=p@(I.astype(float)-O)
    accepted=I.astype(float)+O
    num=(p*y)@(I.astype(float)-O)
    avg=(p*y)@accepted/(p@accepted)
    entrant=p[plus]@y[plus]/p[plus].sum() if p[plus].sum()>0 else np.nan
    signed=num/net if abs(net)>1.e-10 else np.nan
    excess=net-p@(I&(Ni==6))
    return dict(entrant=entrant,gross_in=p@plus,gross_out=p@minus,net=net,net_signal=num,signed=signed,
                bulk=avg,threshold_excess=excess)


def integrate(variant='clean',h=.2):
    """Population limits at a finite h. The measuring coordinate may differ from the true one."""
    p=probabilities(variant)
    out=true(p)
    total=np.zeros(6)
    u,w=leggauss(12)
    # Reported x-1 = (true x - center move)/(1 + radius change) - 1 + error.
    # Flat symmetric quantization error is used for uncertain sub-pixel phases.
    noise,weights=([0.],[1.])
    if variant in ('blur','rounding'):
        # Split at every kink of the translated signed kernel.
        g,v=leggauss(32)
        r=.001 if variant=='rounding' else .2
        limits=np.unique(np.clip([-r,-h,0.,h,r],-r,r))
        a,b=limits[:-1,None],limits[1:,None]
        noise=(.5*((b-a)*g+(a+b))).ravel()
        weights=(.5*(b-a)*v).ravel()
        if variant=='rounding':
            weights/=2.*r
        else:
            weights*=np.exp(-.5*(noise/.02)**2)/(.02*np.sqrt(2.*np.pi))
        assert abs(weights.sum()-1.)<1.e-12
    for side,accept,n,r in [(True,I,Ni,Ri),(False,O,No,Ro)]:
        rad=1.+.025*(side and variant=='radius')
        shift=-.03*(side and variant=='center')
        delta=.25*(side and variant in ('abrupt','center'))
        for e,weight in zip(noise,weights):
            edge=(1.+shift)/rad-1.+e
            for measured_in in [True,False]:
                a,b=(-h,0.) if measured_in else (0.,h)
                if side:
                    b=min(b,edge)
                else:
                    a=max(a,edge)
                if a>=b:
                    continue
                x=.5*((b-a)*u+(a+b))
                z=rad*(x-edge)
                k=.5*(b-a)*w*rad*kernel(abs(x),h)*weight
                rho=1.+z[:,None]*SLOPE
                signal=Y+.15*z[:,None]+delta
                if variant=='curved':
                    rho+=8.*z[:,None]**2+18.*z[:,None]**3
                    signal=signal+10.*z[:,None]**2
                assert np.all(rho>0.)
                sign=1. if measured_in else -1.
                v=p*accept
                total+=np.array([sign*(k@rho)@v,sign*(k@(rho*signal))@v,
                                 (k@rho)@(v*(n==6))*measured_in,sign*(k@rho)@(v*r),
                                 sign*(k@rho)@(v*n),(k@rho)@v*measured_in])
    D,L,C,W,B,H=total
    out.update(variant=variant,h=h,den=D,inside=H,excess=D-C,mark_num=L,
               ratio=L/D if abs(D)>1.e-10 else np.nan,
               richness=W/D if abs(D)>1.e-10 else np.nan,
               count=B/D if abs(D)>1.e-10 else np.nan)
    return out


def score_moments(totals):
    """Batch version of the estimators. Last axis is count, sum A, sum M, sum AM, sum I(=6)."""
    B=totals.shape[1]
    s=totals.sum(axis=1)
    avg=s[:,1:]/s[:,0,None]
    u=(totals[:,:,1:]-totals[:,:,:1]*avg[:,None,:])/s[:,0,None,None]
    D,M,L,C=avg.T
    h=L-D*M
    d,m,l,c=np.moveaxis(u,2,0)
    return dict(D=D,M=M,L=L,C=C,H=h),dict(D=d,L=l,H=l-D[:,None]*m-M[:,None]*d,C=c)


def simulate(variant,seed=410236,reps=1800,B=80,m=200,h=.2):
    """Clustered toy catalogs. One possible galaxy per candidate in a 2h region."""
    rng=np.random.default_rng(seed)
    p=probabilities(variant)
    y=Y if variant!='equal' else np.ones(len(Y))
    truth=true(p,y)
    denominator=truth['net']/(p@(I.astype(float)+O))/h
    num=truth['net_signal']/(p@(I.astype(float)+O))/h
    c=t.ppf(.975,B-1)
    rows=[]
    for j in range(0,reps,25):
        shape=(min(25,reps-j),B,m)
        common=shape[:2]+(1,)
        # Cell-to-cell exposure varies independently from the correlated noise.
        exp=1.+.30*rng.choice([-1.,1.],size=common)
        offset=.65*rng.standard_normal(common)
        k=rng.choice(len(p),size=shape,p=p)
        z=rng.uniform(-h,h,shape)
        inside=z<0
        accepted=np.where(inside,I[k],O[k])
        sign=np.where(inside,1.,-1.)
        mark=y[k]+offset+1.2*rng.standard_normal(shape)
        if variant=='abrupt':
            mark+=.25*inside
        d=accepted*exp*kernel(abs(z),h)*sign
        exact=inside&(Ni[k]==6)
        totals=np.stack([accepted.sum(-1),d.sum(-1),(accepted*mark).sum(-1),
                         (d*mark).sum(-1),(d*exact).sum(-1)],axis=-1)
        avg,score=score_moments(totals)
        D,M,L,H,C=[avg[key] for key in ('D','M','L','H','C')]
        d,l,s,a=[score[key] for key in ('D','L','H','C')]
        def se(r):
            return np.sqrt(B/(B-1)*np.sum(r*r,axis=-1))
        r=truth['signed']
        change=r-truth['bulk']
        # The Fieller set includes r if and only if its defining linear contrast is accepted.
        finite=abs(D)>c*se(d)
        dct=dict(den=D,num=L,den_se=se(d),num_se=se(l),mean=M,
                 den_nonpositive=D<=0.,bounded=finite,reject_equal=abs(H)>c*se(s),
                 reject_count=D-C>t.ppf(.95,B-1)*se(d-a),
                 den_cover=abs(D-denominator)<=c*se(d),num_cover=abs(L-num)<=c*se(l))
        for key,u,target in [('signed',l,r),('change',s,change),('entrant',l,truth['entrant'])]:
            if np.isfinite(target):
                dct[key+'_cover']=abs((H if key=='change' else L)-target*D)<=c*se(u-target*d)
        rows.append(pd.DataFrame(dct))
    a=pd.concat(rows)
    return dict(variant=variant,reps=reps,blocks=B,per_block=m,den_truth=denominator,num_truth=num,
                **truth,den_sd=a.den.std(),num_sd=a.num.std(),**a.mean().to_dict())


def main():
    start=monotonic()
    rows=[integrate(variant,h) for variant in (
        'clean','one_count','curved','rounding','blur','radius','center','abrupt','demote','cancel','none')
        for h in [.2,.1,.05,.025]]
    q=pd.DataFrame(rows)
    q.to_csv(OUT/'edge_toy.csv',index=False,float_format='%.12g')
    print(q[q.h==.2][['variant','entrant','signed','net','den','excess','ratio','count','richness']].round(4).to_string(index=False),flush=True)
    sim=[]
    for j,variant in enumerate(['clean','equal','weak','none','demote','cancel','one_count','abrupt']):
        v=simulate(variant,seed=410236+j)
        sim.append(v)
        print(variant,round(monotonic()-start,1),'s',flush=True)
    p=pd.DataFrame(sim)
    p.to_csv(OUT/'edge_coverage.csv',index=False,float_format='%.12g')
    print(p.round(4).T.to_string())


if __name__=='__main__':
    main()
