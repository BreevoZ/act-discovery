"""Z150. Measure broad and narrow windows on identical valid cluster-centred rings."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd

from . import lrg_orbit_sums as a, tail_window_sums as w
from .compact import signature, write_csv

m, r = a.m, a.r
PATH = m.a.b.BASE/"lrg_spectral.npz"
AUDIT = ["initial","original_angles","cap15","bracketed","sites15","matched",
         "complete","angles","unchanged","new_narrow","original_check",
         "narrow_check","broad_check","broad_count","broad_max"]


def write(name,rows):
    write_csv(m.o.ROOT/"results"/("lrg_spectral_"+name+".csv"),pd.DataFrame(rows))


def coordinates(site):
    events = pd.DataFrame({k:site[k] for k in ["ra","dec","cra","cdec","r"]})
    ra,dec = r.rotate(events)
    j,flow = r.eligibility(ra,dec)
    mask = np.zeros(len(ra),bool)
    mask[j] = True
    for key,sel in [("orbit",slice(None)),("even",slice(0,None,2)),("odd",slice(1,None,2))]:
        np.testing.assert_array_equal(mask.reshape(-1,r.SLOTS)[:,sel].sum(axis=1),site["n_"+key])
    return np.r_[site["ra"],ra[j]],np.r_[site["dec"],dec[j]],j,flow


def paired(clear,index,n):
    """Keep original plus at least half the angles, irrespective of the count at other sites."""
    if (len(index)+n!=len(clear) or len(np.unique(index))!=len(index)
            or np.any(index<0) or np.any(index>=n*r.SLOTS)):
        raise ValueError("index")
    idx = index//r.SLOTS
    counts = np.bincount(idx[clear[n:]],minlength=n)
    keep = clear[:n] & (counts>=8)
    use = keep[idx] & clear[n:]
    return counts,keep,use


def average(x,which,counts,keep):
    if not np.array_equal(np.bincount(which,minlength=len(counts)),counts*keep):
        raise ValueError("denominator")
    arr = np.zeros((len(counts),4))
    np.add.at(arr,which,x)
    arr[keep] /= counts[keep,None]
    return arr


def build():
    site = a.fetch()
    n = len(site["r"])
    m.a.b.pr.check_inputs(m.a.b.LAYERS + m.a.FIELDS)
    x,y,index,flow = coordinates(site)
    clear, native_check = w.mask15(x,y)
    pos = np.flatnonzero(clear)
    print("positions, clean cap",len(x),len(pos),flush=True)
    # The original eligibility already includes the 16 arcmin footprint.
    pixels, check = w.sky_pixels(x[pos],y[pos],w.w.design())
    clean = clear.copy()
    clean[pos] &= pixels[:,5]==0.
    broad = np.zeros((len(x),4))
    broad[pos] = pixels[:,:4]
    counts,keep,use = paired(clean,index,n)
    which = index[use]//r.SLOTS
    if not np.any(keep):
        raise ValueError("no sites")
    same = keep & (counts==site["n_orbit"])
    rem = keep & ~same
    narrow = np.zeros((n,4))
    narrow[same] = site["orbit"][same]
    i = np.flatnonzero(use & rem[index//r.SLOTS])
    i = i[np.argsort(y[n+i],kind="stable")]
    print("supported",keep.sum(),"same circle",same.sum(),"new angles",len(i),flush=True)
    with ExitStack() as stack:
        masks,maps = a.d.im.images(stack)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        actual_error = a.check_pixels(x[:n],y[:n],np.flatnonzero(keep),site["actual"],
                                      masks,maps,1.e-8)
        obs = a.measure(x[n+i],y[n+i],masks,maps,pool)
        err = a.check_pixels(x[n+i],y[n+i],np.arange(len(i)),obs,masks,maps,1.e-8)
        narrow += average(obs,index[i]//r.SLOTS,counts,rem)
    rng = np.random.default_rng(1503636)
    spot = rng.choice(np.flatnonzero(keep),size=min(100,keep.sum()),replace=False)
    orbit = average(broad[n:][use],which,counts,keep)
    for k in spot:
        np.testing.assert_allclose(orbit[k],broad[n:][use & (index//r.SLOTS==k)].mean(axis=0),
                                   atol=1.e-12,rtol=0.)
    audit = np.asarray([n,len(index),clear.sum(),clean.sum(),clean[:n].sum(),keep.sum(),
                        (keep&(counts==16)).sum(),use.sum(),same.sum(),len(i),actual_error,
                        err,check[:4,1].max(),check[0,0],abs(broad[clean]).max()])
    return dict(keep=keep,counts=counts,same=same,broad=np.where(keep[:,None],broad[:n],0.),
                orbit=orbit,narrow=narrow,audit=audit,flow=flow,check=check,cap=native_check)


def fetch(builder=None):
    if builder is None and not PATH.exists():
        raise ValueError("run lrg_spectral_sums")
    ver = signature(Path(__file__),a.PATH,Path(a.__file__),Path(r.__file__),
                    Path(w.__file__),w.CPP,Path(w.w.__file__),Path(w.cl.__file__),
                    m.a.b.pr.DATA/"checksums.json",m.a.FIELDS)
    data = m.a.b.pr.cached(PATH,ver,builder)
    keep = data["keep"]
    if (np.any(keep & (data["counts"]<8)) or np.any(data["counts"]>r.SLOTS)
            or np.any(data["same"] & ~keep) or any(not np.isfinite(x).all() for x in data.values())
            or any(data[key].shape!=(len(keep),4) or np.any(data[key][~keep])
                   for key in ("narrow","broad","orbit"))):
        raise ValueError("invalid paired ring")
    return data


def run(rebuild=False):
    existed = PATH.exists()
    data = fetch(build)
    if rebuild and existed:
        new = build()
        for key,value in data.items():
            np.testing.assert_array_equal(new[key],value)
    checks = dict(zip(AUDIT,data["audit"],strict=True))
    checks.update(size=PATH.stat().st_size,signature=signature(*data.values()))
    print(checks)
    if not rebuild:
        write("audit",[checks])
        write("pixels",[dict(name=key,sites=x[0],maximum=x[1]) for key,x in
                        zip(m.a.FIELDS+["pixels","masked","mask_fraction"],data["check"],strict=True)])


if __name__=="__main__":
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rebuild",action="store_true")
    run(cli.parse_args().rebuild)
