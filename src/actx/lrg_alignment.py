"""Z144. Account for the change on restoring ACT cluster sightlines."""
import numpy as np
import pandas as pd

from . import lrg_alignment_sums as m
from . import lrg_parent as p

z, t = p.z, p.t
NAMES = m.SLICES+["separated", "all"]
RADII = ["inner", "middle", "outer", "all"]
LABELS = ["equal", "change"]
TERMS = ["inclusive", "outside", "difference", "inside_term", "normalization", "denominator"]
SEED = 1442771


def pair(x):
    return np.concatenate([x, x[:, :1]-x[:, 1:2]], axis=1)


def partition(both, inside):
    """Split D_all - D_out, with unnormalised inside terms for each population."""
    counts = both[:, :, :, 0, 0, None]
    if (counts <= 0.).any() or np.any(counts[:, :, 1] > counts[:, :, 0]):
        raise ValueError("invalid counts")
    raw = both[:, :, :, 1, 1:]-both[:, :, :, 0, 1:]
    changes = raw/counts
    diff = changes[:, :, 0]-changes[:, :, 1]
    local = (raw[:, :, 0]-raw[:, :, 1]-inside)/counts[:, :, 0]
    near = inside/counts[:, :, 0]
    denominator = (counts[:, :, 1]/counts[:, :, 0]-1.)*changes[:, :, 1]
    np.testing.assert_allclose(diff, near+local+denominator, atol=1.e-13)
    return pair(np.stack([changes[:, :, 0], changes[:, :, 1], diff, near, local, denominator], axis=2))


def all_cells(field, sizes):
    """Add named overlapping subsets *before* computing uncertainty."""
    f = np.concatenate([field, field.sum(axis=2, keepdims=True)], axis=2)
    f = np.concatenate([f, f[:, :, :, 2:].sum(axis=3, keepdims=True),
                        f.sum(axis=3, keepdims=True)], axis=3)
    if (sizes <= 0.).any():
        raise ValueError("missing denominator")
    return pair(f/sizes[:, :, None, None, None, None, None])


def point_rows(blocks, fn, tags, names):
    val, se, leave = z.leave(blocks, fn)
    if val.shape != tuple(map(len, names)):
        raise ValueError("row definition")
    low, high = leave.min(axis=0), leave.max(axis=0)
    for idx in np.ndindex(*val.shape):
        keys = {k:v[i] for k,v,i in zip(tags,names,idx,strict=True)}
        yield dict(**keys, value=val[idx], se=se[idx], minimum=low[idx], maximum=high[idx])


def details(levels, values, both, area):
    data = np.concatenate((both.reshape(len(levels),2,-1), values.reshape(len(levels),2,-1)), axis=2)
    blocks = p.split_blocks(levels, data.reshape(len(levels), -1), (6,0))
    blocks = [g[(g[:,0]+g[:,data.shape[-1]]) > 0.] for g in blocks]
    blocks = [g for g in blocks if len(g)]
    def fields(x):
        raw = x.reshape(len(x),2,-1)
        return raw[:, :, :20].reshape((len(x),)+both.shape[1:]), raw[:, :, 20:].reshape((len(x),)+values.shape[1:])
    def decomp(x):
        b, v = fields(x)
        return partition(b, v[:, :, :, :, 0, 1, 1:].sum(axis=(2,3)))
    def summary(x):
        b, v = fields(x)
        return all_cells(v, b[:, :, 0, 0, 0])
    names = (p.POPS, TERMS, m.a.FIELDS)
    part = [dict(area=area, **row) for row in point_rows(blocks, decomp, ["pop","term","field"], names)]
    names = (p.POPS, RADII, NAMES, m.CASES, LABELS, m.FIELDS)
    rows = []
    for row in point_rows(blocks, summary, ["pop","radius","dz","case","stat","field"], names):
        if area != "joint" and (row["pop"] != "difference" or row["radius"] != "inner"):
            continue
        if row["case"] != "all" and (row["radius"] != "inner" or
                row["field"] not in ["probability","y4"] or row["dz"] not in ["compatible","separated"]):
            continue
        rows.append(dict(area=area, **row))
    return part, rows

def categories(values, both, case=0):
    mass = both[:, :, 0, 0, :1]
    center = values[:, :, 0, :, case, 1, :2]
    return np.concatenate((mass, center[:, :, 0], center[:, :, 2:].sum(axis=2)), axis=2)


def primary(x):
    s = x.reshape(len(x), 2, 5)
    if (s[:, :, 0] <= 0.).any():
        raise ArithmeticError("empty population")
    result = s[:, :, 1:] / s[:, :, :1]
    return result[:, 0]-result[:, 1]


def run():
    levels, vv, bb = m.merge([m.fetch(tag) for tag in m.a.TAGS])
    values, both = vv.sum(axis=2), bb.sum(axis=2)
    np.testing.assert_allclose(both[:, :, 0, 0, 0].sum(axis=0), [1129415., 7383531.])
    terms, estimates, tests, covs, origin = [], [], [], [], []
    for j, region in enumerate(["NGC","SGC","joint"]):
        v, b = (values, both) if j == 2 else (vv[:, :, j], bb[:, :, j])
        r, q = details(levels, v, b, region)
        terms.extend(r)
        estimates.extend(q)
    # Reconcile with the independent calculation outside each cluster.
    expected = pd.read_csv(m.o.ROOT/"results"/"lrg_parent_sensitivity.csv")
    row = expected.query("width == 6 and contrast == 'cluster_effect'").iloc[0]
    chosen = [r for r in terms if r["area"]=="joint" and r["pop"]=="difference"
              and r["term"]=="difference" and r["field"]=="y4"]
    np.testing.assert_allclose([r["value"] for r in chosen], [row.value], atol=1.e-11)
    baseline = both[:, :, 0, 0, 1].sum(axis=0)/both[:, :, 0, 0, 0].sum(axis=0)
    x = categories(values, both)
    for label, means in [("zero",np.zeros(2)), ("unit", baseline), ("common", np.full(2,.03))]:
        adjusted = x.copy()
        adjusted[:, :, 2::2] -= x[:, :, 1::2]*means[None, :, None]
        val, error, _ = z.leave(p.split_blocks(levels, adjusted.reshape(len(x), -1), (6,0)), primary)
        for k, tag in enumerate(["compatible","separated"]):
            origin.append(dict(origin=label, lrg=means[0], random=means[1], dz=tag,
                               value=val[2*k+1], se=error[2*k+1]))
    for grid in t.m.GRIDS:
        blocks = p.split_blocks(levels, x.reshape(len(x), -1), grid)
        obs = primary(x.sum(axis=0, keepdims=True))[0]
        raw = z.boot(blocks, reps=t.REPS, seed=SEED)
        draws = primary(raw)
        se, q, lo, hi = t.simultaneous(obs, draws)
        mx = (abs(draws-obs)/se).max(axis=1)
        meta = dict(width=grid[0],offset=grid[1],first=len(blocks[0]),second=len(blocks[1]),
                    draws=len(draws))
        cov = np.cov(draws,rowvar=False)
        for j in range(4):
            adj = (1+np.count_nonzero(mx >= abs(obs[j])/se[j]))/(len(mx)+1)
            tests.append(dict(**meta, dz=["compatible","separated"][j//2],
                         field=m.FIELDS[j%2], value=obs[j], se=se[j], critical=q,
                         lo=lo[j], hi=hi[j], adjusted=adj))
            covs.append(dict(**meta, index=j, **{"cov"+str(i): v for i,v in enumerate(cov[j])}))
    for k, rows in [("budget",terms),("effects",estimates),("test",tests),("cov",covs),("origin",origin)]:
        m.write(k, rows)
    print(pd.DataFrame(tests).head(4).to_string(index=False))
    print(pd.DataFrame(terms).query("area=='joint' and field=='y4' and pop=='difference'").to_string(index=False))


if __name__ == "__main__":
    run()
