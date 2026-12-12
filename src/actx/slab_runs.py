"""W4d. Restartable fixed-seed slabs with a bounded pool and short in-flight batches."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
from time import monotonic
import numpy as np
from .slab import Slab,native,MODELS,SHAPE,D,SIGMA
from .tracer_pair import FOLDER,atomic
from .fetch import raw

REFERENCE=32
TRIALS=1024
SEED=278154
VERSION=1


def identity(tag):
    h=hashlib.sha256(str((VERSION,tag,MODELS[tag],SHAPE,D,SIGMA,REFERENCE,TRIALS,SEED)).encode())
    for name in ['linear.py','slab.py','slab.cpp','dual_radial.py','edge_project.py']:
        h.update(Path(__file__).with_name(name).read_bytes())
    h.update(raw('cosm000').read_bytes())
    return h.hexdigest()


def path(tag):
    return FOLDER/f'slabs_{tag}.npz'


def run(tag,resume=False,workers=5):
    start=monotonic()
    if not 1<=workers<=8:
        raise ValueError('Invalid worker count')
    native()
    model=Slab(tag)
    ix=list(MODELS).index(tag)
    dest=path(tag)
    key=identity(tag)
    k=0
    draws=np.zeros((TRIALS,2,11))
    ref=None
    if resume and dest.exists():
        with np.load(dest) as f:
            if str(f['identity'])!=key:
                raise ValueError('Changed simulation settings, begin from scratch')
            k=int(f['done'])
            ref={name:f[name] for name in ['uniform','variance','linear','exact']}
            draws[:k]=f['data'][:k]
    def work(j):
        r=np.random.default_rng([SEED,ix,j])
        return model.uniform(r) if j<REFERENCE else model.simulate(r)
    def save():
        atomic(dest,identity=key,dimensions=model.shape,latent=model.variance,done=k,data=draws,**ref)
        print(tag,k,round(monotonic()-start,1),flush=True)
    print(tag,'voxel dimensions',model.shape,'Gaussian variance',model.variance,flush=True)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        if ref is None:
            fields=list(zip(*pool.map(work,range(REFERENCE))))
            ref=dict(zip(['uniform','variance','linear','exact'],map(np.stack,fields)))
            save()
        while k<TRIALS:
            stop=min(k+32,TRIALS)
            draws[k:stop]=np.stack(list(pool.map(work,range(k+REFERENCE,stop+REFERENCE))))
            k=stop
            save()


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--resume',action='store_true')
    parser.add_argument('--workers',type=int,default=5)
    args=parser.parse_args()
    for tag in MODELS:
        run(tag,resume=args.resume,workers=args.workers)

