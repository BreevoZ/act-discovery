"""Finite-sample sensitivity of the Z144 redshift-separated contribution.

Replace ONE redshift per cluster, including all the randoms associated
with that centre. Worst-case sets are specific to a quantity. These are
deterministic lower envelopes on this catalogue, not confidence limits.
"""
from fractions import Fraction
from math import fsum

import numpy as np
import pandas as pd

from . import lrg_orbit
from .compact import ROOT, write_csv

FIELDS = ("probability", "y4")
MODELS = ("omit", "any", "pct01", "pct03", "pct05", "pct10")
BUDGETS = (0, 1, 5, 10, 25, 50, 100)


def possibilities(z, initial):
    """Exact ordering of the two boundaries of each non-separated interval.

    Even indices represent boundaries and odd indices the intervening open
    cells. A point on a shared boundary can differ from both adjacent cells.
    Include the reference and all displacement limits in the partition.
    """
    central = Fraction(float(initial))
    redshifts = [Fraction(float(v)) for v in z]
    if not redshifts or min(redshifts) < 0 or central < 0:
        raise ValueError("expected a populated centre with nonnegative redshifts")
    boundaries = [((10*x-1)/11, (10*x+1)/9) for x in redshifts]
    points = {Fraction(0), central}
    for lo, hi in boundaries:
        if lo >= 0:
            points.add(lo)
        points.add(hi)
    ranges = {}
    for model in MODELS[2:]:
        delta = Fraction(int(model[-2:]), 100)*(1+central)
        ranges[model] = (max(Fraction(0), central-delta), central+delta)
        points.update(ranges[model])
    edges = sorted(points)
    index = {value: 2*j for j, value in enumerate(edges)}
    # The final open cell extends to infinity.
    sample = [t for a, b in zip(edges, edges[1:]+[edges[-1]+2], strict=True)
              for t in (a, (a+b)/2)]
    lo = np.array([index.get(a, -1) for a, _ in boundaries])
    hi = np.array([index[b] for _, b in boundaries])
    j = np.arange(len(sample))[:, None]
    membership = (j < lo) | (j > hi)
    available = {"any": slice(None)}
    available.update({key: slice(index[a], index[b]+1) for key, (a, b) in ranges.items()})
    return redshifts, sample, membership, index[central], available


def centre(z, initial, weight):
    """All minima and a direct witness check using the defining inequality."""
    if weight.ndim != 2 or len(weight) != len(z) or not np.isfinite(weight).all():
        raise ValueError("inconsistent event weights")
    redshifts, sample, membership, base, available = possibilities(z, initial)
    outcomes = membership @ weight
    original = outcomes[base]
    minima = [np.minimum(original, 0.)]
    checks = {base}
    for model in MODELS[1:]:
        sl = available[model]
        pos = np.argmin(outcomes[sl], axis=0) + (sl.start or 0)
        minima.append(outcomes[pos, np.arange(weight.shape[1])])
        checks.update(pos)
    for j in checks:
        t = sample[j]
        direct = [10*abs(x-t) > 1+t for x in redshifts]
        if not np.array_equal(direct, membership[j]):
            raise AssertionError("unattained redshift bound")
    loss = original - np.stack(minima)
    if np.any(loss < 0.):
        raise ArithmeticError("the original redshift must be feasible")
    return original, loss, membership[base], len(sample), len(checks)


def envelope(value, decreases):
    """Worst retained sum at each budget. A crossing index of -1 means none."""
    loss = np.asarray(decreases)
    if loss.ndim != 1 or not np.isfinite(loss).all() or np.any(loss < 0):
        raise ValueError("nonnegative losses required")
    ordered = np.sort(loss)[::-1]
    # Use long accumulation for the lookup, then check the two sides with fsum.
    rough = np.longdouble(value)-np.r_[np.longdouble(0), ordered.cumsum(dtype=np.longdouble)]
    crosses = np.flatnonzero(rough <= 0.)
    k = int(crosses[0]) if len(crosses) else -1

    def keep(n):
        return fsum([value, *(-ordered[:n])])

    if k < 0 and keep(len(loss)) <= 0:
        raise ArithmeticError("unresolved crossing")
    if k >= 0 and (keep(k) > 0 or (k > 0 and keep(k-1) <= 0)):
        raise ArithmeticError("ambiguous crossing")
    return dict(crossing=k, before=keep(k-1) if k > 0 else None,
                at=keep(k) if k >= 0 else None,
                lower=keep(len(loss)), **{"k"+str(b): keep(b) for b in BUDGETS})


def collect(n, site):
    """Form the original contributions before any angular-support cuts."""
    total = n.sum(axis=0)
    if total.shape != (2,) or (total <= 0).any() or lrg_orbit.m.a.FIELDS[0] != "y4":
        raise ValueError("parent population")
    pop = site["tag"]//2
    if not np.isin(pop, [0, 1]).all() or (site["r"] > 2.1).any():
        raise ValueError("expected the Z144 inner disk")
    inc = (1-2*pop.astype(int))*(site["u"]-1.)/total[pop]
    weight = np.column_stack([inc, inc*site["actual"][:, 0]])
    centers = site["center"]
    perm = np.argsort(centers, kind="stable")
    blocks = np.split(perm, 1+np.flatnonzero(np.diff(centers[perm])))
    observed, losses, photometric = [], [], []
    candidates = witnesses = 0
    orig = site["dz"] >= 2
    for block in blocks:
        head = block[0]
        for column in ("zc", "spec"):
            if not np.all(site[column][block] == site[column][head]):
                raise ValueError("inconsistent centre")
        value, loss, flag, size, checked = centre(site["z"][block], site["zc"][head], weight[block])
        if not np.array_equal(flag, orig[block]):
            raise ArithmeticError("redshift class disagrees with the archived classification")
        observed.append(value)
        losses.append(loss)
        photometric.append(not site["spec"][head])
        candidates += size
        witnesses += checked
    values = np.array([fsum(x) for x in zip(*observed, strict=True)])
    np.testing.assert_allclose(values, weight[orig].sum(axis=0), rtol=2.e-12, atol=1.e-15)
    audit = dict(ngal=int(total[0]), nrand=int(total[1]), sites=len(pop), centres=len(blocks),
                 photometric=sum(photometric), candidates=candidates, witnesses=witnesses,
                 separated_gal=int(np.sum(orig & (pop == 0))),
                 separated_rand=int(np.sum(orig & (pop == 1))))
    return values, np.stack(losses), np.array(photometric), audit


def budgets(value, losses, phot):
    """Unrestricted replacement envelopes, including an exploratory mixed case.

    In the mixed case first exhaust the photometric budget at no cost, then
    count changes to spectroscopic redshifts. No redshift is shared between
    catalogued centres. Individual losses are nonnegative and additive.
    """
    if losses.shape != phot.shape or phot.dtype.kind != "b":
        raise ValueError("need one flag per cluster")
    free = fsum([value, *(-losses[phot])])
    settings = [("all", value, losses), ("photometric", value, losses[phot]),
                ("spec_after_phot", free, losses[~phot])]
    table, curves = [], []
    for name, start, loss in settings:
        data = envelope(start, loss)
        table.append(dict(population=name, eligible=len(loss), **data))
        ranked = np.sort(loss)[::-1]
        for k in range(min(len(loss), 150)+1):
            curves.append(dict(population=name, k=k, lower=fsum([start, *(-ranked[:k])])))
    np.testing.assert_allclose(table[0]["lower"], table[2]["lower"], atol=2.e-17)
    np.testing.assert_allclose(table[1]["lower"], table[2]["k0"], atol=2.e-17)
    return table, curves


def run():
    _, n, _, site = lrg_orbit.load()
    values, loss, phot, audit = collect(n, site)
    ref = pd.read_csv(ROOT / "results/lrg_alignment_test.csv")
    prior = ref[(ref.width == 6) & (ref.offset == 0) & (ref.dz == "separated")].set_index("field")
    np.testing.assert_allclose(values, prior.loc[list(FIELDS), "value"], rtol=1.e-10, atol=1.e-15)
    rows = []
    for population, keep in (("photometric", phot), ("all", np.ones(len(phot), bool))):
        for j, model in enumerate(MODELS):
            for i, field in enumerate(FIELDS):
                cols = envelope(values[i], loss[keep, j, i])
                rows.append(dict(population=population, eligible=int(keep.sum()), field=field,
                                 model=model, **cols))
    data = pd.DataFrame(rows)
    write_csv(ROOT / "results/lrg_redshift_audit.csv", pd.DataFrame([audit]))
    write_csv(ROOT / "results/lrg_redshift_stress.csv", data)
    supplemental, curves = [], []
    for i, field in enumerate(FIELDS):
        limits, points = budgets(values[i], loss[:, MODELS.index("any"), i], phot)
        supplemental.extend(dict(field=field, **r) for r in limits)
        curves.extend(dict(field=field, **r) for r in points)
    write_csv(ROOT / "results/lrg_redshift_mixed.csv", pd.DataFrame(supplemental))
    write_csv(ROOT / "results/lrg_redshift_curve.csv", pd.DataFrame(curves))
    print(audit)
    print(data[["population", "model", "field", "crossing", "k0", "k10", "lower"]].to_string(index=False))


if __name__ == "__main__":
    run()
