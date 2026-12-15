"""Z146. Changes per chance alignment and a random-profile decomposition."""
import numpy as np
import pandas as pd

from . import lrg_alignment as prior
from . import lrg_xray as xt
from .compact import write_csv

m, p, z, t = prior.m, prior.p, prior.z, prior.t
ORDERS = m.SLICES[2:]
RADII = prior.RADII[:3]
STATS = ["equal", "weighted", "change", "p_g", "p_r", "dp_g", "dp_r",
         "dp", "mu", "dy", "predicted", "residual"]
FAMILY = {
    "ratios": [(k, j) for k in ORDERS+["difference"] for j in STATS[:3]],
    "fields": [(k, j) for k in ORDERS+["sum"] for j in STATS[-2:]],
}
SEED = 1467168


def pack(n, values, pooled=False):
    """Store paired totals followed by order, equal/change, incidence/field."""
    if n.ndim != 2 or n.shape[1] != 2 or values.shape != n.shape+(2,2,2):
        raise ValueError("expected populations, two orderings, states and fields")
    if pooled:
        values = values.sum(axis=2, keepdims=True)
    return np.concatenate([n[:, :, None], values.reshape(len(n), 2, -1)], axis=2).reshape(len(n), -1)


def unpack(raw):
    x = raw.reshape(len(raw), 2, -1)
    if x.shape[-1] not in [5,9]:
        raise ValueError("bad layout")
    return x[:, :, 0], x[:, :, 1:].reshape(len(x), 2, -1, 2, 2)


def supported(raw):
    n, v = unpack(raw)
    chance = v[:, 1, :, :, 0].cumsum(axis=2)
    return np.isfinite(raw).all(axis=1) & (n>0).all(axis=1) & (chance>0).all(axis=(1,2))


def estimate(raw):
    if not supported(raw).all():
        raise ArithmeticError("empty control or population")
    n, v = unpack(raw)
    normalized = v / n[:, :, None, None, None]
    pg, pr = normalized[:, 0, :, :, 0], normalized[:, 1, :, :, 0]
    equal, weighted = np.moveaxis(pg.cumsum(axis=2)/pr.cumsum(axis=2)-1., 2, 0)
    dp = pg[:, :, 1]-pr[:, :, 1]
    mu = normalized[:, 1, :, 0, 1]/pr[:, :, 0]
    dy = normalized[:, 0, :, 1, 1]-normalized[:, 1, :, 1, 1]
    predicted = dp*mu
    centered = (v[:, :, :, 1, 1]-mu[:, None, :]*v[:, :, :, 1, 0])/n[:, :, None]
    residual = centered[:, 0]-centered[:, 1]
    np.testing.assert_allclose(predicted+residual, dy, atol=5.e-14)
    return np.stack([equal, weighted, weighted-equal, pg[:, :, 0], pr[:, :, 0],
                     pg[:, :, 1], pr[:, :, 1], dp, mu, dy, predicted, residual], axis=-1)


def project(raw, family):
    x = estimate(raw)
    if x.shape[1] != 2:
        raise ValueError("need both redshift orderings")
    if family == "ratios":
        y = x[:, :, :3]
        extra = y[:, :1]-y[:, 1:]
    elif family == "fields":
        y = x[:, :, -2:]
        extra = y.sum(axis=1, keepdims=True)
    else:
        raise ValueError("family")
    return np.concatenate([y, extra], axis=1).reshape(len(x), -1)


def group(levels, x, grid):
    return [a for a in xt.supported(p.split_blocks(levels,x,grid)) if len(a)]


def joint(blocks, grid, reps=t.REPS):
    point = sum(g.sum(axis=0, keepdims=True) for g in blocks)
    raw = z.boot(blocks, reps=reps, seed=SEED)
    ok = supported(raw)
    meta = dict(width=grid[0],offset=grid[1],blocks=sum(map(len,blocks)),draws=len(raw),
                missing=int((~ok).sum()),usable=bool(ok.mean() >= .99))
    tests, matrices = [], []
    if not meta["usable"]:
        return meta,tests,matrices
    for family, labels in FAMILY.items():
        def fn(u):
            return project(u, family)
        val, jack, leave = z.leave(blocks,fn)
        np.testing.assert_allclose(val, fn(point)[0], atol=1.e-13)
        trial = fn(raw[ok])
        se, q, lo, hi = t.simultaneous(val, trial)
        cov = np.cov(trial,rowvar=False)
        mx = (abs(trial-val)/se).max(axis=1)
        for i,(order,stat) in enumerate(labels):
            keys = dict(**meta,family=family,order=order,stat=stat)
            adj = (1+np.count_nonzero(mx >= abs(val[i])/se[i]))/(len(trial)+1)
            tests.append(dict(**keys,value=val[i],se=se[i],critical=q,lo=lo[i],hi=hi[i],
                              adjusted=adj,jack=jack[i],minimum=leave[:,i].min(),maximum=leave[:,i].max()))
            for j,(other,term) in enumerate(labels):
                matrices.append(dict(**keys,other=other,term=term,cov=cov[i,j]))
    return meta,tests,matrices


def diagnostic(levels, sample, n, values, cases):
    rows = []
    for i, radius in enumerate(RADII):
        for j, case in enumerate(cases):
            if j and (i or case not in ["spec","no_public_spec","radio_clear","clip3"]):
                continue
            raw = values[:, :, i, 2:, j, :, :2]
            for pooled in ([True,False] if sample=="ACT" else [True]):
                x = pack(n, raw, pooled)
                blocks = group(levels,x,(6,0))
                names = (["separated"] if pooled else ORDERS, STATS)
                for row in prior.point_rows(blocks, estimate, ["order","stat"], names):
                    rows.append(dict(sample=sample,radius=radius,case=case,**row))
    return rows


def audit(rows):
    # Reproduce Z144 and Z145 fixed-denominator contributions on both populations.
    d = pd.DataFrame(rows)
    for cat, name in [("ACT","alignment"),("outside","xray"),("inclusive","xray")]:
        old = pd.read_csv(m.o.ROOT/"results"/("lrg_"+name+"_effects.csv"))
        if name == "xray":
            old = old[old["sample"]==cat]
        old = old.query("area=='joint' and pop=='difference' and stat=='change'")
        use = d[(d["sample"]==cat) & (d["case"]=="all") & d.stat.isin(["dp","dy"])]
        for r in use.itertuples():
            f = "y4" if r.stat=="dy" else "probability"
            prev = old[(old["case"]=="all") & (old.radius==r.radius) &
                       (old.dz==r.order) & (old.field==f)]
            if len(prev)!=1:
                raise ArithmeticError("missing earlier contribution")
            np.testing.assert_allclose([r.value, r.se],prev[["value","se"]].iloc[0].values,
                                       atol=1.e-13, rtol=1.e-9)


def run():
    levels, vv, bb = m.merge([m.fetch(tag) for tag in m.a.TAGS])
    n, v = bb.sum(axis=2)[:, :, 0, 0, 0], vv.sum(axis=2)
    rows = diagnostic(levels, "ACT", n, v, m.CASES)
    x = pack(n, v[:, :, 0, 2:, 0, :, :2])
    coverage, tests, matrices = [], [], []
    for grid in t.m.GRIDS:
        meta, new, cov = joint(group(levels,x,grid),grid)
        coverage.append(meta)
        tests.extend(new)
        matrices.extend(cov)
    levels, vv, nn = xt.m.merge([xt.m.fetch(tag) for tag in xt.m.a.TAGS])
    for j,name in enumerate(xt.m.SAMPLES):
        rows.extend(diagnostic(levels, name, nn[:, :, :, j].sum(axis=2),
                               vv[:, :, :, j].sum(axis=2), xt.m.CASES))
    audit(rows)
    for tag,data in [("effects",rows), ("coverage",coverage), ("test",tests), ("cov",matrices)]:
        write_csv(m.o.ROOT/"results"/("lrg_relative_"+tag+".csv"), pd.DataFrame(data))
    print(pd.DataFrame(tests).head(15)[["order","stat","value","lo","hi","adjusted"]].to_string(index=False))


if __name__ == "__main__":
    run()
