"""Z147. Separate angular, radial and between-system terms with a paired ratio bootstrap."""
import numpy as np
import pandas as pd

from . import lrg_orbit_sums as a, lrg_relative as r

p,z,t,m = r.p,r.z,r.t,r.m
TERMS = ["radius", "system", "angle", "residual", "change", "mean_term",
         "orbit", "angle_raw", "dp", "dropped_dy", "dropped_dp",
         "dropped_centered", "reference", "full_residual", "full_change"]
SEED = 1478289


def bins(radius, nb, score=None):
    """Equal solid angles. The final boundary is included."""
    if not np.all((radius>=0.) & (radius<=m.SHELLS[0])) or nb<=0:
        raise ValueError("outside disk")
    h = m.o.geo.ARCMIN / 2.
    scaled = (np.sin(h*radius)/np.sin(h*m.SHELLS[0]))**2
    index = np.minimum(np.floor(nb*scaled).astype(int),nb-1)
    if score is None:
        return index, nb
    return index+nb*(score>=6.).astype(int), 2*nb


def load():
    site = a.fetch()
    levels, _, bb = m.merge([m.fetch(tag) for tag in m.a.TAGS])
    n = bb.sum(axis=2)[:, :, 0, 0, 0]
    group = np.searchsorted(levels,site["level"])
    np.testing.assert_array_equal(levels[group],site["level"])
    return levels, n, group, site


def pack(n, group, site, orders=(2,3), nb=6, field=0, case="default"):
    """Use total populations. Save dropped positions in one separate slot per order."""
    count = site["n_orbit"]
    keep = count >= 8
    inc = site["u"]-1.
    method = "orbit"
    if case=="complete":
        keep &= count==a.SLOTS
    elif case in ("even","odd"):
        keep &= (site["n_even"]>0) & (site["n_odd"]>0)
        method = case
    elif case=="clip3":
        inc = site["clip"]-1.
    elif case in ("radio","no_public_spec"):
        keep &= site[case]
    elif case not in ("default","snr"):
        raise ValueError("unsupported case")
    k, b = bins(site["r"],nb,site["score"] if case=="snr" else None)
    code = np.where(keep,k,b)
    actual, orbit = site["actual"][:,field], site[method][:,field]
    value = np.stack([np.ones(len(group)),actual,orbit,inc,inc*actual,inc*orbit],axis=1)
    use = np.isin(site["dz"],orders)
    if len(set(orders))!=len(orders):
        raise ValueError("duplicate order")
    shape = (len(n),2,len(orders),b+1)
    order_index = np.argmax(site["dz"][use,None]==np.asarray(orders)[None],axis=1)
    key = np.ravel_multi_index([group[use],site["tag"][use]//2,order_index,code[use]],shape)
    sums = np.stack([np.bincount(key,weights=x,minlength=np.prod(shape))
                     for x in value[use].T],axis=1).reshape(shape+(6,))
    return np.concatenate([n[:,:,None],sums.reshape(len(n),2,-1)],axis=2).reshape(len(n),-1)


def extract(x, orders):
    v = x.reshape(len(x),2,-1)
    return v[:, :, 0], v[:, :, 1:].reshape(len(x),2,orders,-1,6)


def supported(x, orders=2):
    n,v = extract(x, orders)
    return np.all(n>0.,axis=1) & (v[:,1,:,:-1,0]>0.).all(axis=(1,2))


def estimate(x, orders=2):
    if not supported(x,orders).all():
        raise ArithmeticError("missing random bin")
    n,v = extract(x,orders)
    random = v[:,1,:,:-1,:3]  # count, original and orbit sums at random events
    mean = random.sum(axis=2)
    mu, mu_m = mean[:,:,1]/mean[:,:,0],mean[:,:,2]/mean[:,:,0]
    all_r = mean+v[:,1,:,-1,:3]
    mu0 = all_r[:,:,1]/all_r[:,:,0]
    profile = random[:,:,:,2]/random[:,:,:,0]
    delta = (v[:,0,:,:,3:]/n[:,0,None,None,None] -
             v[:,1,:,:,3:]/n[:,1,None,None,None])
    dp, dy, dm = np.moveaxis(delta[:,:,:-1].sum(axis=2),2,0)
    miss_p, miss_y = np.moveaxis(delta[:,:,-1,:2],2,0)
    radial = ((profile-mu_m[:,:,None])*delta[:,:,:-1,0]).sum(axis=2)
    system = (delta[:,:,:-1,2]-profile*delta[:,:,:-1,0]).sum(axis=2)
    angular = dy-dm-(mu-mu_m)*dp
    residual = dy-mu*dp
    reference = (mu-mu0)*dp
    missed = miss_y-mu0*miss_p
    full_residual = dy+miss_y-mu0*(dp+miss_p)
    np.testing.assert_allclose(radial+system+angular,residual,atol=1.e-13)
    np.testing.assert_allclose(residual+missed+reference,full_residual,atol=1.e-13)
    result = np.stack([radial,system,angular,residual,dy,mu*dp,dm,dy-dm,dp,
                       miss_y,miss_p,missed,reference,full_residual,dy+miss_y],axis=-1)
    return np.concatenate([result,result.sum(axis=1,keepdims=True)],axis=1)


def primary(x):
    return estimate(x)[:,-1,:4]


def joint(blocks,grid,reps=t.REPS):
    raw = z.boot(blocks, reps=reps,seed=SEED)
    ok = supported(raw)
    meta = dict(width=grid[0],offset=grid[1],blocks=sum(map(len,blocks)),draws=len(raw),
                missing=int((~ok).sum()),usable=bool(ok.mean()>=.99))
    if not meta["usable"]:
        return meta, [], []
    val = primary(sum(g.sum(axis=0,keepdims=True) for g in blocks))[0]
    draws = primary(raw[ok])
    se,q,lo,hi = t.simultaneous(val,draws)
    cov = np.cov(draws,rowvar=False)
    mx = (abs(draws-val)/se).max(axis=1)
    tests, matrices = [], []
    for i, name in enumerate(TERMS[:4]):
        adj = (1+np.count_nonzero(mx>=abs(val[i])/se[i]))/(len(draws)+1)
        tests.append(dict(**meta,term=name,value=val[i],se=se[i],critical=q,
                          lo=lo[i],hi=hi[i],adjusted=adj))
        matrices.append(dict(**meta,term=name,**dict(zip(TERMS[:4],cov[i],strict=True))))
    return meta,tests,matrices


def cases():
    yield "default",6,0,(2,3)
    for key in ["complete","even","odd","clip3","radio","no_public_spec","snr"]:
        yield key,6,0,(2,3)
    for j in [3,12]:
        yield "default",j,0,(2,3)
    for i in range(1,4):
        yield "default",6,i,(2,3)
    yield "default",6,0,(0,)
    yield "default",6,0,(1,)


def details(blocks,case,nb,field,orders):
    raw = sum(g.sum(axis=0,keepdims=True) for g in blocks)
    n,v = extract(raw,len(orders))
    support,rows = [],[]
    meta = dict(case=case,nb=nb,field=m.a.FIELDS[field])
    names = [m.SLICES[k] for k in orders]
    ok = all(supported(raw-g,len(orders)).all() for g in blocks)
    for k,name in enumerate(names):
        for j,pop in enumerate(p.POPS[:2]):
            z0 = v[0,j,k]
            support.append(dict(**meta,order=name,pop=pop,n=n[0,j],usable=ok,
                                included=int(z0[:-1,0].sum()),dropped=int(z0[-1,0]),
                                minimum_bin=int(z0[:-1,0].min())))
    if not ok:
        return support,rows
    def fn(x):
        return estimate(x,len(orders))
    for row in r.prior.point_rows(blocks, fn, ["order","term"], (names+["sum"],TERMS)):
        if row["order"]=="sum" and len(names)==1:
            continue
        rows.append(dict(**meta,**row))
    return support,rows


def audit(rows):
    d = pd.DataFrame(rows).query("nb==6 and case=='default' and field=='y4'")
    old = pd.read_csv(a.o.ROOT/"results"/"lrg_relative_test.csv")
    for order in ["foreground","background","sum"]:
        x = d[(d.order==order) & (d.term=="full_residual")].iloc[0]
        y = old[(old.width==6) & (old.order==order) & (old.stat=="residual")].iloc[0]
        np.testing.assert_allclose([x.value,x.se,x.minimum,x.maximum],
                                   [y.value,y.jack,y.minimum,y.maximum],atol=1.e-13)
    old = pd.read_csv(a.o.ROOT/"results"/"lrg_alignment_effects.csv").query(
        "area=='joint' and pop=='difference' and radius=='inner' and stat=='change' and case=='all' and field=='y4'")
    for order in m.SLICES+["sum"]:
        x = d[(d.order==order) & (d.term=="full_change")].iloc[0]
        y = old[old.dz==("separated" if order=="sum" else order)].iloc[0]
        np.testing.assert_allclose([x.value,x.se],[y.value,y.se],atol=1.e-13)


def run():
    levels, n, groups, sites = load()
    effects, support, tests, matrices, coverage = [], [], [], [], []
    for k,(case,nb,field,orders) in enumerate(cases()):
        values = pack(n,groups,sites,orders,nb,field,case)
        a0, rows = details(r.group(levels,values,(6,0)),case,nb,field,orders)
        effects.extend(rows)
        support.extend(a0)
        if k==0:
            for grid in t.m.GRIDS:
                meta, new, cov = joint(r.group(levels,values,grid),grid)
                coverage.append(meta)
                tests.extend(new)
                matrices.extend(cov)
    audit(effects)
    for name, data in [("support",support),("effects",effects),("test",tests),
                       ("cov",matrices),("coverage",coverage)]:
        a.write(name,data)
    print(pd.DataFrame(support).head(4).to_string(index=False))
    print(pd.DataFrame(tests).head(4).to_string(index=False))


if __name__=="__main__":
    run()
