"""W4c. Full-sample selection injection repeats with CPU reference and optional approved GPU."""
from contextlib import nullcontext
import argparse
from functools import lru_cache
import ctypes as ct
from time import monotonic
import numpy as np
from .class_graph import Protected,solve,Projection,rejected,EDGES,ARCMIN,Radial,REMOTE,DISTANT,FILTERS,send
from .class_graph import compile_local,I64,F64,calculate
from .gpu_kernel import kernel
from .selection_stress import SEED,table,load,xyz,atomic,path,FOLDER,EPS
from .repeat_forecast import metric,SAMPLES

U8=np.ctypeslib.ndpointer(dtype=np.uint8,flags='C_CONTIGUOUS')
DRAWS=128
BATCH=96
DEST=FOLDER/'selection_trials.npz'


@lru_cache(maxsize=1)
def native():
    lib=compile_local('assignment_mc')
    i=ct.c_int
    lib.prepare.argtypes=[i,i,F64,I64,F64,U8,I64,I64]
    lib.prepare.restype=i
    lib.evaluate.argtypes=[i,i,i,U8]+[F64]*7
    lib.evaluate.restype=i
    return lib


def allocate(n,max_reps=BATCH):
    return kernel('assignment_mc',[n*n,len(EDGES)*16,n*24,8,32,32,n*max_reps*16,n*max_reps*16])


class Design:
    def __init__(self,pos,z,label,scale):
        n=self.n=len(z)
        k=len(EDGES)-1
        if not (pos.shape==(n,3) and z.ndim==1 and label.shape==(n,) and scale.shape==(4,)
                and set(np.unique(label))=={0,1} and np.isfinite(pos).all() and 4<=n<=17000):
            raise ValueError('Invalid sample')
        p=np.ascontiguousarray(pos,float)
        cls=np.ascontiguousarray(label,np.int64)
        theta=(2.*np.sin(.5*ARCMIN*EDGES[:-1]))**2
        D=np.zeros((n,k),np.int64)
        T=np.zeros((3,k),np.int64)
        code=np.zeros((n,n),np.uint8)
        if native().prepare(n,k,p,cls,theta,code,D,T):
            raise ValueError('Invalid positions')
        P=Projection(D,rejected(p,None))
        y=Protected(P,cls,T,FILTERS[:,1:])
        B=Radial(z,None,np.ones(n),None,REMOTE,DISTANT)
        a=np.c_[y.original@scale,y.a@scale]*B.dim
        b=y.b@scale*B.dim
        u=P.U@a
        u[:,1]+=y.U@b
        self.sky=[code,a,np.c_[u,cls],b,REMOTE[:-1],B.c]
        self.z=np.column_stack([z,B.a])
        self.s=cls*2-1
        self.t=np.cos(2.*np.pi*z/.05)
        assert all(v.flags.c_contiguous for v in self.sky)

    def run(self,idx,gpu=None,workers=4,skip=False):
        n,r=idx.shape
        if not (n==self.n and 1<=r<=BATCH and idx.min()>=0 and idx.max()<self.n):
            raise ValueError('Invalid assignment array')
        v=np.ascontiguousarray(self.z[idx])
        out=np.empty((n,r,2))
        if gpu is None:
            status=native().evaluate(n,r,workers,*self.sky,v,out)
            if status:
                raise ValueError('Invalid CPU call')
        else:
            gpu(((n+7)//8,(r+31)//32,1),(32,8,1),[n,r],self.sky+[v],out,skip=len(self.sky) if skip else 0)
        return out.sum(axis=0)

    def inject(self,b,trials):
        idx=[]
        for seed in trials:
            key=[SEED,int(b),19] if seed==0 else [SEED,int(b),19,int(seed)]
            idx.extend(send(self.s,self.t,eps,np.random.default_rng(key)) for eps in EPS)
        return np.column_stack(idx)


def smoke(gpu=None):
    for n in [549,1240]:
        rng=np.random.default_rng([6720,n])
        x=xyz(rng.uniform(0.,2.,n),rng.uniform(-1.,1.,n))
        z=rng.uniform(.42,.62,n)
        z[1:7]=z[0]+np.array([.015,.025,.035,.050,.080,.105])
        c=rng.integers(0,2,n)
        h=rng.normal(size=4)
        obj=Design(x,z,c,h)
        idx=np.c_[np.arange(n),obj.inject(n,[0,1,2])]
        result=calculate(x,z,c[:,None],obj.t,idx)[0]
        v=np.stack([h@result[k][1:] for k in ['raw','clean']],axis=1)
        cpu=obj.run(idx)
        np.testing.assert_allclose(v,cpu,atol=1.e-10,rtol=1.e-10)
        print('Graph comparison',n,abs(v-cpu).max(),flush=True)
        for r in [9,54,BATCH]:
            ix=obj.inject(n,np.arange(1,r//3+1))
            y=obj.run(ix)
            if gpu is not None:
                u=obj.run(ix,gpu)
                print('GPU check',n,r,abs(y-u).max(),flush=True)
                np.testing.assert_allclose(y,u,atol=1.e-10,rtol=1.e-10)


def cell(frame,g,n,b,h):
    rng=np.random.default_rng([SEED,int(b)])
    d=frame.iloc[g[b][rng.choice(len(g[b]),n,replace=False)]]
    return Design(xyz(d.ra.values,d.dec.values),np.log1p(d.z.values),d.strips.values,h)


def measure(use_gpu=False,resume=False):
    start=monotonic()
    f=load('lrg')
    frame=table('lrg',True)
    g=frame.groupby('block').indices
    _,c,s=metric(f['basis'][:,1,1:],f['V'][:,1,1:,1:],SAMPLES['lrg'][2])
    w=s/s.sum()
    h=c/s[:,None]
    with np.load(path('lrg',True)) as z:
        np.testing.assert_equal(z['block'],f['block'])
        pre=np.stack([np.einsum('ij,ijk->ik',h,z[name][:,0,1:,1:]) for name in ['raw','clean']],axis=-1)
    trials=np.zeros((len(w),DRAWS,len(EPS),2))
    control=np.zeros((len(w),2))
    first=0
    if resume and DEST.exists():
        with np.load(DEST) as z:
            np.testing.assert_equal(f['block'],z['block'])
            np.testing.assert_equal(EPS,z['epsilon'])
            first=int(z['end'])
            trials[:first]=z['draws'][:first]
            control[:first]=z['control'][:first]
            np.testing.assert_allclose(pre[:first],z['original'][:first],atol=1.e-9)
    peak=f['n'].argmax()
    context=allocate(int(f['n'].max())) if use_gpu else nullcontext()
    with context as gpu:
        smoke(gpu)
        for k in range(first,len(w)):
            b=f['block'][k]
            obj=cell(frame,g,f['n'][k],b,h[k])
            ix=obj.inject(b,[0])
            y=obj.run(ix,gpu)
            control[k,0]=abs(y-pre[k]).max()
            np.testing.assert_allclose(y,pre[k],rtol=1.e-9,atol=1.e-9)
            for a in range(0,DRAWS,BATCH//len(EPS)):
                seeds=np.arange(a+1,min(DRAWS,a+BATCH//len(EPS))+1)
                ix=obj.inject(b,seeds)
                out=obj.run(ix,gpu,skip=True)
                trials[k,a:a+len(seeds)]=out.reshape(len(seeds),len(EPS),2)
                if gpu is not None and a==0 and (k%40==0 or k==peak):
                    check=obj.run(ix[:,:6])
                    e=abs(check-out[:6]).max()
                    control[k,1]=e
                    np.testing.assert_allclose(check,out[:6],rtol=1.e-9,atol=1.e-9)
                    print('Sample CPU check',k,obj.n,e,flush=True)
            if (k+1)%20==0 or k+1==len(w):
                atomic(DEST,block=f['block'],epsilon=EPS,original=pre,w=w,draws=trials,control=control,end=k+1)
                print('Saved',k+1,'elapsed',round(monotonic()-start,1),flush=True)
            del obj
    print('Control errors',control.max(axis=0),'seconds',round(monotonic()-start,1),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--gpu',action='store_true')
    parser.add_argument('--check',action='store_true')
    parser.add_argument('--resume',action='store_true')
    cfg=parser.parse_args()
    if cfg.check:
        with (allocate(1240) if cfg.gpu else nullcontext()) as gpu:
            smoke(gpu)
    else:
        measure(cfg.gpu,cfg.resume)

