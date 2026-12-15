"""Z145. Test transfer of the ACT signs to X-ray-selected centres on different sightlines."""
import numpy as np
import pandas as pd

from . import lrg_alignment as prior
from . import lrg_xray_sums as m

p, z, t = prior.p, prior.z, prior.t
SEED = 1456187


def supported(blocks):
    return [x[(x[:, 0]+x[:, x.shape[1]//2]) > 0.] for x in blocks]


def details(levels, values, n, tag, region):
    data = np.concatenate((n[:, :, None], values.reshape(len(n),2,-1)), axis=2)
    grouped = supported(p.split_blocks(levels,data.reshape(len(n),-1),(6,0)))
    blocks = [x for x in grouped if len(x)]
    def summary(x):
        raw = x.reshape(len(x),2,-1)
        v = raw[:, :, 1:].reshape((len(x),)+values.shape[1:])
        return prior.all_cells(v, raw[:, :, 0])
    names = (p.POPS, prior.RADII, prior.NAMES, m.CASES, prior.LABELS, m.m.FIELDS)
    rows = []
    for row in prior.point_rows(blocks,summary,["pop","radius","dz","case","stat","field"],names):
        if region != "joint" and (row["pop"] != "difference" or row["radius"] != "inner"):
            continue
        if row["case"] != "all" and (row["radius"] != "inner" or
                row["field"] not in ["probability","y4"] or row["dz"] not in ["compatible","separated"]):
            continue
        rows.append(dict(sample=tag,area=region,**row))
    return rows


def project(values, n):
    inner = values[:, :, 0, :, 0, 1, :2]
    return np.concatenate((n[:, :, None], inner[:, :, 0], inner[:, :, 2:].sum(axis=2)),axis=2)


def joint(blocks, grid, tag, reps=t.REPS):
    blocks = [x for x in blocks if len(x)]
    obs = prior.primary(sum(x.sum(axis=0,keepdims=True) for x in blocks))[0]
    raw = z.boot(blocks, reps=reps, seed=SEED)
    ok = np.all(raw[:, [0,5]] > 0., axis=1)
    meta = dict(sample=tag,width=grid[0],offset=grid[1],blocks=sum(map(len,blocks)),
                draws=len(raw),missing=int((~ok).sum()),usable=ok.mean()>=.99)
    if not meta["usable"]:
        return meta, [], []
    trial = prior.primary(raw[ok])
    se, q, lo, hi = t.simultaneous(obs,trial)
    cov = np.cov(trial,rowvar=False)
    mx = (abs(trial-obs)/se).max(axis=1)
    tests, matrices = [], []
    for k in range(4):
        adj = (1+np.count_nonzero(mx >= abs(obs[k])/se[k]))/(len(trial)+1)
        row = dict(**meta,dz=["compatible","separated"][k//2],field=m.m.FIELDS[k%2],
                   value=obs[k],se=se[k],critical=q,lo=lo[k],hi=hi[k],adjusted=adj)
        tests.append(row)
        matrices.append(dict(**meta,index=k,**{"cov"+str(i):v for i,v in enumerate(cov[k])}))
    return meta,tests,matrices


def run():
    levels, vv, nn = m.merge([m.fetch(tag) for tag in m.a.TAGS])
    effects, tests, matrices, coverage, support = [], [], [], [], []
    for j, sample in enumerate(m.SAMPLES):
        for i, region in enumerate(["NGC","SGC","joint"]):
            if i == 2:
                values, n = vv[:, :, :, j].sum(axis=2), nn[:, :, :, j].sum(axis=2)
            else:
                values, n = vv[:, :, i, j], nn[:, :, i, j]
            effects.extend(details(levels, values, n, sample, region))
            for k,pop in enumerate(p.POPS[:2]):
                direct = values[:, k, 0, :, 0, 0, 0].sum(axis=0)
                support.append(dict(sample=sample,area=region,pop=pop,n=int(n[:,k].sum()),
                            cells=len(np.unique(levels[n[:,k]>0.]//2)),
                            **dict(zip(m.m.SLICES,direct.astype(int),strict=True))))
        x = project(values,n).reshape(len(levels),-1)
        for grid in t.m.GRIDS:
            blocks = supported(p.split_blocks(levels,x,grid))
            meta, rows, cov = joint(blocks, grid, sample)
            coverage.append(meta)
            tests.extend(rows)
            matrices.extend(cov)
    for k, rows in [("effects",effects),("test",tests),("cov",matrices),
                    ("coverage",coverage),("support",support)]:
        m.write(k, rows)
    print(pd.DataFrame(support).query("area=='joint'").to_string(index=False))
    print(pd.DataFrame(tests).query("width==6").to_string(index=False))


if __name__ == "__main__":
    run()
