"""Z143. Changes of a global LRG stack without neighbour or ELG cuts."""
import numpy as np
import pandas as pd

from . import lrg_parent_sums as a
from . import radio_completeness_levels as ref

t, z = ref.t, ref.z
PRIMARY = ["local_c", "catalogue"]
POPS = ["LRG", "random", "difference"]
DESIGNS = ["full", "core", "ends"]
SEED = 1436205
NMODES = 6
# Output axes are replicate, population including the difference, sample, statistic, field.
STATS = a.MODES[:NMODES] + ["change_" + k for k in a.MODES[1:NMODES]] + ["low", "large"]


def estimate(x):
    """Re-estimate population denominators on every draw. Paired subtraction last."""
    den = x[:, :, :, :NMODES, :1]
    if (den <= 0.).any():
        raise ArithmeticError("missing population")
    levels = x[:, :, :, :NMODES, 1:] / den
    delta = levels[:, :, :, 1:] - levels[:, :, :, :1]
    low = x[:, :, :, 6:7, 1:] / den[:, :, :, :1]
    value = np.concatenate((levels, delta, low, delta[:, :, :, :1]-low), axis=3)
    return np.concatenate((value, value[:, :1]-value[:, 1:2]), axis=1)


def counts(levels, v):
    rows = []
    for i, pop in enumerate(POPS[:2]):
        for j, sample in enumerate(a.SAMPLES):
            raw = v[:, i, j]
            total = raw.sum(axis=0)
            n = total[0, 0]
            cells = np.unique(levels[raw[:, 0, 0] > 0]//2)
            row = dict(pop=pop, sample=sample, n=int(n), cells=len(cells),
                       high=int(total[-1, 0]), mean_c=total[4, 0]/n, moved=total[1, -1]/n,
                       mean_weight=total[3, 0]/n)
            for k, name in enumerate(a.MODES[:NMODES]):
                row["neff_"+name] = total[k, 0]**2 / total[k, -2]
            rows.append(row)
    return rows


def split_blocks(levels, v, scale):
    shape = v.shape[1:]
    blocks = z.collapse(levels, scale, v.reshape(len(v), -1))
    return [x.reshape((len(x),)+shape) for x in blocks if len(x)]


def describe(blocks, area):
    # All cells move together for all fields and weights within a regional deletion.
    value, error, leave = z.leave(blocks, estimate)
    minimum, maximum = leave.min(axis=0), leave.max(axis=0)
    rows = []
    for i, pop in enumerate(POPS):
        for j, sample in enumerate(a.SAMPLES):
            for k, stat in enumerate(STATS):
                for l, field in enumerate(a.FIELDS):
                    pos = i, j, k, l
                    rows.append(dict(area=area, pop=pop, sample=sample, field=field, stat=stat,
                                     value=value[pos], se=error[pos],
                                     minimum=minimum[pos], maximum=maximum[pos]))
    return rows


def selected(x):
    return np.stack([x[:, 2, :3, STATS.index("change_"+mode), 0] for mode in PRIMARY],
                    axis=-1).reshape(len(x), -1)


def comparisons(x):
    """Exploratory changes in estimates, preserving the covariance with the main sample."""
    level = x[:, 2, :, :, 0]
    first = level[:, 0, STATS.index("change_local_c")]
    def delta(sample, mode):
        return level[:, a.SAMPLES.index(sample), STATS.index("change_"+mode)]
    result = {"catalogue_minus_local": delta("full", "catalogue")-first,
              "raw_c_minus_local": delta("full", "raw_c")-first,
              "cluster_effect": delta("clusters_kept", "local_c")-first,
              "radio_effect": delta("radio_clear", "local_c")-first,
              "ends_minus_core": delta("ends", "local_c")-delta("core", "local_c"),
              "high_minus_low": delta("high", "local_c")-delta("low", "local_c"),
              "local_w_minus_local": delta("full", "local_w")-first,
              "absent_neighbour_cut": delta("core", "local_c")-delta("earlier", "local_c")}
    return list(result), np.column_stack(list(result.values()))

def ratios(center, draws, meta):
    def one(target, pop, sample, mode, xi, yi):
        covariance = np.cov(np.column_stack((xi[1:], yi[1:])), rowvar=False)
        kind, lower, upper = ref.fieller(xi[0], yi[0], covariance)
        return dict(**meta, target=target, pop=pop, sample=sample, mode=mode,
                    base=xi[0], change=yi[0], value=yi[0]/xi[0] if xi[0] else np.nan,
                    kind=kind, lo=lower, hi=upper, wrong=(xi[1:]*xi[0] <= 0.).sum(),
                    v00=covariance[0, 0], v01=covariance[0, 1], v11=covariance[1, 1])
    x = np.concatenate((center, draws), axis=0)[..., 0]
    rows = []
    for i, sample in enumerate(a.SAMPLES):
        for mode in PRIMARY:
            k = STATS.index("change_"+mode)
            rows.append(one("fractional", "difference", sample, mode, x[:, 2, i, 0], x[:, 2, i, k]))
        rows.append(one("high_share", "LRG", sample, "local_c",
                        x[:, 0, i, STATS.index("change_local_c")], x[:, 0, i, -1]))
    return rows


def joint(data, grid, seed=SEED, reps=t.REPS):
    arrays = [group[..., :2] for group in data]
    shape = arrays[0].shape[1:]
    center = estimate(sum(x.sum(axis=0, keepdims=True) for x in arrays))
    vec = z.boot([x.reshape(len(x), -1) for x in arrays], reps=reps, seed=seed)
    sums = vec.reshape((len(vec),)+shape)
    keep = np.all(sums[:, :, :3, :NMODES, 0] > 0., axis=(1, 2, 3))
    other = np.all(sums[:, :, :, :NMODES, 0] > 0., axis=(1, 2, 3))
    meta = dict(width=grid[0], offset=grid[1], first=len(data[0]), second=len(data[1]),
                draws=reps, missing=int((~keep).sum()), secondary_missing=int((~other).sum()))
    if not keep.all():
        narrow = estimate(sums[keep, :, :3])
    elif other.all():
        narrow = estimate(sums)
    else:
        narrow = estimate(sums[:, :, :3])
    out = dict(test=[], sensitivity=[], ratios=[], cov=[])
    def family(name, params, level, sim):
        obs, trial = level[0], sim
        se, q, lo, hi = t.simultaneous(obs, trial)
        mx = (abs(trial-obs)/se).max(axis=1)
        for j, label in enumerate(params):
            adjusted = (1+np.count_nonzero(mx >= abs(obs[j])/se[j]))/(len(trial)+1)
            out[name].append(dict(**meta, **label, value=obs[j], se=se[j], critical=q, lo=lo[j],
                                  hi=hi[j], adjusted=adjusted))
        return np.cov(trial, rowvar=False)
    names = [dict(sample=j, mode=k) for j in DESIGNS for k in PRIMARY]
    if keep.mean() >= .99:
        cov = family("test", names, selected(center), selected(narrow))
        for i, label in enumerate(names):
            for j, col in enumerate(names):
                out["cov"].append(dict(**meta, **label, other_sample=col["sample"],
                                       other_mode=col["mode"], covariance=cov[i, j]))
    if other.mean() >= .99:
        full = narrow if other.all() else estimate(sums[other])
        tags, value = comparisons(center)
        family("sensitivity", [dict(contrast=tag) for tag in tags], value, comparisons(full)[1])
        out["ratios"] = ratios(center, full, meta)
    out["coverage"] = [dict(**meta, primary_ok=keep.mean() >= .99, secondary_ok=other.mean() >= .99)]
    return out


def run():
    levels, table = a.merge([a.fetch(key) for key in a.TAGS])
    print(a.verify(levels, table), flush=True)
    joint_values = table.sum(axis=2)
    a.write("support", counts(levels, joint_values))
    detail = []
    for area, raw in [("joint", joint_values), ("NGC", table[:, :, 0]), ("SGC", table[:, :, 1])]:
        blocks = split_blocks(levels, raw[..., :5], (6, 0))
        # Only exclude cells empty in every population for this cap.
        active = [x[x[:, :, :, 0, 0].sum(axis=(1, 2)) > 0.] for x in blocks]
        detail.extend(describe([x for x in active if len(x)], area))
    a.write("levels", detail)
    tables = {}
    for grid in t.m.GRIDS:
        blocks = split_blocks(levels, joint_values[..., :2], grid)
        rows = joint(blocks, grid)
        for name, entries in rows.items():
            tables.setdefault(name, []).extend(entries)
    for key, rows in tables.items():
        a.write(key, rows)
    print(pd.DataFrame(tables["test"]).head(6).to_string(index=False))
    print(pd.DataFrame(tables["coverage"]).to_string(index=False))


if __name__ == "__main__":
    run()
