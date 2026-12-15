"""Z147. Actual and azimuthally averaged fields at every central ACT/LRG or random site."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import lrg_alignment_sums as m, radio_rotation_data as r
from .compact import signature, write_csv

a, c, p, d, o = m.a, m.c, m.p, m.d, m.o
PATH = a.b.BASE/"lrg_orbit.npz"
AUDIT = ["total","sites","reused","angles","eight","complete","original_pixel_error",
         "new_angle_error","reused_angle_error","old_numerator_error"]
SLOTS = r.SLOTS


def write(name, rows):
    write_csv(o.ROOT/"results"/("lrg_orbit_"+name+".csv"), pd.DataFrame(rows))


def select(tag, index, cluster, score):
    code = a.TAGS.index(tag)
    ids, ra, dec, info = a.read(tag,index)
    cl,spec,source = cluster
    near, j, radial, multiple = m.endpoints(ra,dec,cl)
    ok = radial <= m.SHELLS[0]
    i, j, radius = near[ok], j[ok], radial[ok]
    shell, dz = m.classes(radius, info["z"][i], cl.z[j])
    if np.any(shell):
        raise ValueError("central events")
    levels, group = np.unique(2*m.s.rs.sky_blocks(ra, dec)+(info["ntile"] >= 3.), return_inverse=True)
    old = m.fetch(tag)
    np.testing.assert_array_equal(old["levels"], levels)
    np.testing.assert_array_equal(np.bincount(group), old["both"][:, 0, 0, 0])
    h = c.strata(group, np.full(len(ra),code%2),info)
    comp = info["weight_comp"]
    u = c.normalize(h,comp)
    clipped = c.normalize(h,np.minimum(comp,3.))
    x = pd.DataFrame(dict(tag=code,ident=ids[i],ra=ra[i],dec=dec[i],z=info["z"][i],center=j,
              cra=cl.ra[j],cdec=cl.dec[j],zc=cl.z[j],score=score[j],r=radius,dz=dz,
              spec=spec[j],no_public_spec=spec[j] & (source[j]!="PublicSpec"),one=~multiple[ok],
              level=levels[group[i]],comp=comp[i],u=u[i],clip=clipped[i]))
    print(tag,"within 2.1 arcmin",len(x), flush=True)
    return x


def earlier(t):
    q, s = d.selected()
    links = r.anchors(q,s)
    record = r.collect(links)
    sub = links[(links.catalog=="ACT") & (links.r<=m.SHELLS[0])]
    labels = q.id.values[sub.anchor.values]
    target = t[t.tag < 2]
    where = pd.Index(target.ident.values).get_indexer(labels)
    if np.any(where<0) or len(np.unique(where))!=len(where):
        raise ValueError("earlier LRG identity")
    old = target.iloc[where]
    cols = ["ra","dec","cra","cdec","center","r"]
    np.testing.assert_array_equal(old[cols].values,sub[cols].values)
    prev = sub.index.values
    return old.index.values, record["valid"][prev], record["field"][prev, :, :, 1]


def average(valid, field):
    """Preserve the original unit per site independently of how many angles passed."""
    if field.shape != valid.shape+(4,) or not np.isfinite(field).all() or np.any(field[~valid]):
        raise ValueError("angle fields")
    result = {}
    for name, idx in [("orbit",slice(None)),("even",slice(0,None,2)),("odd",slice(1,None,2))]:
        n = valid[:,idx].sum(axis=1)
        vals = field[:,idx].sum(axis=1, dtype=float)
        result[name] = np.divide(vals,n[:,None],out=np.zeros_like(vals),where=n[:,None]>0)
        result["n_"+name] = n
    return result


def controls(t):
    old, valid0, field0 = earlier(t)
    ra, dec = r.rotate(t)
    fresh = np.ones(len(t),bool)
    fresh[old] = False
    valid = np.zeros((len(t), SLOTS), bool)
    valid[old] = valid0
    new = np.flatnonzero(np.repeat(fresh,SLOTS))
    field = np.zeros(valid.shape+(4,))
    field[old] = field0
    # Verify the old mask values, including rejected angles, in the same mask pass.
    test = old[np.unique(np.linspace(0,len(old)-1,160,dtype=int))]
    check = (test[:,None]*SLOTS+np.arange(SLOTS)).ravel()
    combined = np.r_[new,check]
    idx, flow = r.eligibility(ra[combined], dec[combined])
    probe = idx[idx>=len(new)]-len(new)
    np.testing.assert_array_equal(np.sort(probe),np.flatnonzero(valid.ravel()[check]))
    new = new[idx[idx<len(new)]]
    valid.ravel()[new] = True
    return ra,dec,fresh,new,valid,field,flow


def measure(x,y,masks,maps,pool):
    values = np.empty((len(x),4))
    for start in range(0,len(x),a.BATCH):
        j = slice(start,start+a.BATCH)
        raw = c.a.a.sample(x[j],y[j],masks,maps,pool)
        values[j] = raw[:,:,1,0]-raw[:,:,1,1]
    return values


def check_pixels(ra,dec,idx,value,masks,maps,tol):
    if not len(idx):
        return 0.
    pick = idx[np.unique(np.linspace(0,len(idx)-1,72,dtype=int))]
    direct = p.audit.w.pixels(ra[pick],dec[pick],masks,maps)
    error = abs(direct[:,:,1,0]-direct[:,:,1,1]-value[pick]).max()
    if error > tol:
        raise ArithmeticError("native pixels")
    return error


def compare(tag, x, f):
    old = m.fetch(tag)
    group = np.searchsorted(old["levels"],x.level.values)
    predicates = [np.ones(len(x),bool), x.spec.values,x.no_public_spec.values,x.one.values,
                  x.radio.values,np.ones(len(x),bool),x.comp.values>=3.]
    marks = [(keep, x["clip"].values if case=="clip3" else x.u.values)
             for case,keep in zip(m.CASES,predicates,strict=True)]
    value = m.grouped(group,len(old["levels"]),np.zeros(len(x),int),x.dz.values,f,marks)[:,0]
    expected = old["values"][:,0]
    np.testing.assert_allclose(value, expected, rtol=1.e-11, atol=3.e-10)
    return abs(value-expected).max()


def build():
    a.b.pr.check_inputs(a.TAGS+a.b.LAYERS+a.FIELDS)
    selected = a.fresh_selection(a.TAGS)
    cluster = m.cluster_info()
    with m.s.c.catalog.table("act") as hd:
        score = hd["fixed_SNR"].astype(float)
        np.testing.assert_array_equal(hd["RADeg"],cluster[0].ra)
        np.testing.assert_array_equal(hd["decDeg"],cluster[0].dec)
    t = pd.concat([select(tag,selected[tag][0],cluster,score) for tag in a.TAGS],ignore_index=True)
    sizes = [len(selected[tag][0]) for tag in a.TAGS]
    del selected
    cat = p.z.p.raw()
    tree = cKDTree(o.rb.xyz(cat["ra"],cat["dec"]))
    rx,ry = t.ra.values,t.dec.values
    t["radio"] = c.a.radio(rx,ry,cat,tree)[0] > 126.
    del tree,cat
    ra,dec,fresh,idx,valid,field,flow = controls(t)
    loc = field.reshape(-1,4)
    print("new angles",len(idx),"reused",valid[~fresh].sum(),flush=True)
    with ExitStack() as stack:
        masks,maps = d.im.images(stack)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        order = np.argsort(ry,kind="stable")
        original = np.empty((len(t),4))
        original[order] = measure(rx[order],ry[order],masks,maps,pool)
        loc[idx] = measure(ra[idx],dec[idx],masks,maps,pool)
        audits = []
        for k,tag in enumerate(a.TAGS):
            keep = t.tag.values==k
            n = valid[keep].sum(axis=1)
            original_error = check_pixels(rx,ry,np.flatnonzero(keep),original,masks,maps,1.e-8)
            v = np.flatnonzero(valid.ravel() & np.repeat(keep,SLOTS))
            errors = [check_pixels(ra,dec,v[flag[v//SLOTS]],loc,masks,maps,tol)
                      for flag,tol in [(fresh,1.e-8),(~fresh,5.e-6)]]
            diff = compare(tag,t[keep],original[keep])
            audits.append([sizes[k],keep.sum(),(keep&~fresh).sum(),n.sum(),(n>=8).sum(),
                           (n==SLOTS).sum(),original_error,*errors,diff])
    return dict(**{col:t[col].values for col in t.columns},actual=original,**average(valid,field),
                audit=np.asarray(audits),flow=flow)


def fetch(builder=None):
    if builder is None and not PATH.exists():
        raise ValueError("run lrg_orbit_sums")
    version = signature(Path(__file__),Path(m.__file__),Path(r.__file__),r.PATH,
                        *[m.path(tag) for tag in a.TAGS], SLOTS,a.FIELDS)
    data = a.b.pr.cached(PATH,version,builder)
    n = data["n_orbit"]
    if (np.any(n<0) or np.any(n>SLOTS) or not np.array_equal(n,data["n_even"]+data["n_odd"])
          or data["actual"].shape!=(len(n),4) or np.any(data["r"]>m.SHELLS[0])
          or any(not np.isfinite(x).all() for x in data.values())):
        raise ValueError("site summary")
    return data


def run(rebuild=False):
    existed = PATH.exists()
    data = fetch(build)
    if rebuild and existed:
        other = build()
        for key, value in data.items():
            np.testing.assert_array_equal(other[key],value)
    rows = [dict(tag=tag,**dict(zip(AUDIT,t,strict=True))) for tag,t in zip(a.TAGS,data["audit"],strict=True)]
    print(pd.DataFrame(rows).to_string(index=False))
    print("stored",PATH.stat().st_size,signature(*data.values()))
    if not rebuild:
        write("audit",rows)


if __name__=="__main__":
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--rebuild",action="store_true")
    run(cli.parse_args().rebuild)
