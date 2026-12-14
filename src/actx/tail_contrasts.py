"""Shared completeness contrasts on a fixed set of observed sightlines."""
import numpy as np


TRIPLET = ['c1', 'c2', 'c3', 'd21', 'd32', 'curve']
FOUR = ['four_c1', 'four_c2', 'four_c3', 'four_c4', 'four_d43', 'four_curve']
TERMS = ['unit', 'direct', 'small', 'large', 'dominance', *TRIPLET, *FOUR]
META = ['n', 'strata', 'high_n', 'high_mass', 'moved', 'three_h', 'n1', 'n2', 'n3', 'four_h']


def total(index, v, n):
    if v.ndim == 1:
        return np.bincount(index, weights=v, minlength=n)
    return np.column_stack([np.bincount(index, weights=f, minlength=n) for f in v.T])


def divide(x, n):
    return np.divide(x, n[:, None], out=np.zeros_like(x, dtype=float), where=n[:, None] > 0.)


def counts(h, weight, field):
    """Exact classes one through four. Include every object in the full response."""
    if not (weight.min() >= 1. and np.array_equal(weight, np.rint(weight))):
        raise ValueError('C must be a positive integer')
    nh = h.max()+1
    use = weight <= 4
    key = h[use]*4 + weight[use].astype(int) - 1
    n = np.bincount(key, minlength=4*nh)
    x = divide(total(key, field[use], 4*nh), n)
    return n.reshape(nh, 4), x.reshape(nh, 4, -1)


def harmonic(n):
    mass = np.zeros(len(n))
    valid = (n > 0).all(axis=1)
    mass[valid] = n.shape[1] / (1./n[valid]).sum(axis=1)
    return mass


def reduce(cell, size, h, C, field, per=None):
    """Return block totals, usable with any spatial resampling, and additive counts.

    The initial mass per object must be constant in a stratum. The pair with
    maximum C=2 is a unique term. Subtracting it gives all pairs involving C>=3.
    """
    if not (len(cell) == len(h) == len(C) == len(field)) or not len(h):
        raise ValueError('length')
    if cell.min() < 0 or cell.max() >= size or not np.isfinite(field).all() or field.ndim != 2:
        raise ValueError('cell or field')
    if per is None:
        per = np.ones(len(h))
    if per.min() <= 0. or not np.isfinite(per).all():
        raise ValueError('mass')
    unique, idx = np.unique(h, return_index=True)
    if not np.array_equal(unique, np.arange(len(unique))):
        raise ValueError('stratum labels')
    base, group = per[idx], cell[idx]
    if not (np.array_equal(cell, group[h]) and np.array_equal(per, base[h])):
        raise ValueError('nonconstant stratum')
    nh = len(idx)
    n, means = counts(h, C, field)
    n0 = np.bincount(h)
    s = np.bincount(h, weights=C)
    u = C * (n0/s)[h]
    np.testing.assert_allclose(np.bincount(h, weights=u), n0, rtol=1.e-10)
    mass = base * n0
    q = base * n[:, 0] * n[:, 1] / s
    d21 = means[:, 1] - means[:, 0]
    d32 = means[:, 2] - means[:, 1]
    direct = total(h, (per * (u - 1.))[:, None] * field, nh)
    small = q[:, None]*d21
    tri = base * harmonic(n[:, :3])
    full = base * harmonic(n)
    totals = np.empty((size, len(TERMS), field.shape[1] + 1))
    for j, x in enumerate([base[:, None] * total(h, field, nh), direct, small,
                           direct - small, direct - 2.*small]):
        totals[:, j] = total(group, np.column_stack([mass, x]), size)
    for names, m, values in [
            (TRIPLET, tri, [*means[:, :3].transpose(1, 0, 2), d21, d32, d32-d21]),
            (FOUR, full, [*means.transpose(1, 0, 2), means[:, 3]-means[:, 2], d32-d21])]:
        for tag, y in zip(names, values, strict=True):
            totals[:, TERMS.index(tag)] = total(group, np.column_stack([m, m[:, None]*y]), size)
    high = total(h, (C >= 3.).astype(float), nh)
    moved = total(h, .5*per*abs(u-1.), nh)
    meta = total(group, np.column_stack([n0, np.ones(nh), high, high*base, moved,
                 tri > 0., n[:, :3]*(tri > 0.)[:, None], full > 0.]), size)
    return totals, meta


def lookup(totals, label, col=0):
    return totals[:, TERMS.index(label)][:, [0, col+1]]
