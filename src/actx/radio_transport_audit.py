"""Z127b. Direct kept means, cross-fit influences and a descriptive error allocation."""
import numpy as np
import pandas as pd

from . import radio_transport as t
from .compact import write_csv

CUTS = np.array([10, 72, 144, 60, 126])
MIX = np.array([[1., 0., 0., 0., 0.], [-1., .5, .5, 0., 0.], [0., .5, .5, 0., 0.],
                [0., 0., 0., 1., 0.], [0., 0., 0., 0., 1.]])
DIM = len(CUTS)


def shift(n, field, use):
    """Inputs are totals in radio bins, with the final dimension indexing the five cuts."""
    keep = (n[..., None] * use).sum(axis=-2)
    return (field * use).sum(axis=-2) / keep - field.sum(axis=-2) / n.sum(axis=-1, keepdims=True)


class Direct:
    def __init__(self, data, layer=0):
        self.fold, _ = t.assignment(data.levels)
        _, self.idx = np.unique(data.levels // 2, return_inverse=True)
        self.size = 1 + self.idx.max()
        self.f = np.array([int(self.fold[self.idx == i][0]) for i in range(self.size)])
        np.testing.assert_array_equal(self.fold, self.f[self.idx])
        self.w = data.mass
        self.n = data.n
        self.y = data.sums[..., layer][..., [0, 0, 0, 1, 1]]
        self.keep = (np.r_[data.edges, np.inf][:, None] > CUTS)
        self.expanded = self.n[..., None]
        self.ref = self.y[:, :, -1:] / self.expanded[:, :, -1:]
        self.field = self.y - self.expanded * self.ref
        self.actual = shift(self.n, self.y, self.keep)
        self.sums = self.expanded.sum(axis=2)
        inside = self.expanded * ~self.keep
        self.hits = inside.sum(axis=2)
        self.p = self.hits / self.sums
        self.centered = ((self.y * ~self.keep).sum(axis=2)
                         - (self.y * self.keep).sum(axis=2) / (self.sums - self.hits) * self.hits)
        self.islands = [np.flatnonzero(self.fold == j) for j in range(2)]

    def train(self, coeff):
        out, simple = [], []
        for i in self.islands:
            count = (coeff[i, None] * self.n[i, 1]).sum(axis=0)
            numerator = (coeff[i, None, None] * self.field[i, 1]).sum(axis=0)
            q = (coeff[i, None] * self.hits[i, 1]).sum(axis=0)
            if np.any(count <= 0.) or np.any(q <= 0.):
                raise ValueError('empty training bin')
            out.append(numerator / count[:, None])
            simple.append((coeff[i, None] * self.centered[i, 1]).sum(axis=0) / q)
        return np.array(out), np.array(simple)

    def literal(self, weights):
        coeff = weights[self.idx]
        profiles, jumps = self.train(coeff)
        prediction = self.expanded * profiles[1 - self.fold, None]
        selected = shift(self.n, prediction, self.keep)
        crude = -self.p * jumps[1 - self.fold, None]
        w = coeff * self.w

        def pool(changes):
            return np.average(changes[:, 0] - changes[:, 1], axis=0, weights=w) @ MIX.T
        obs, pred, simple = map(pool, [self.actual, selected, crude])
        return np.stack([obs, pred, obs - pred, simple, obs - simple])

    def influences(self):
        profiles, _ = self.train(np.ones(len(self.n)))
        prediction = self.expanded * profiles[1 - self.fold, None]
        discrepancy = self.actual - shift(self.n, prediction, self.keep)
        direct = discrepancy[:, 0] - discrepancy[:, 1]
        error = np.average(direct, axis=0, weights=self.w)
        evaluation = (direct - error) * self.w[:, None] / self.w.sum()
        train = np.zeros_like(evaluation)
        for j, rows in enumerate(self.islands):
            other = self.islands[1 - j]
            n = self.expanded[other]
            kept = n * self.keep
            pattern = kept / kept.sum(axis=2, keepdims=True) - n / n.sum(axis=2, keepdims=True)
            variation = np.sum((pattern[:, 0] - pattern[:, 1]) * self.w[other, None, None], axis=0)
            # Every training group affects all opposite-region forecasts.
            x = self.field[rows, 1] - self.expanded[rows, 1] * profiles[j]
            df = x / self.expanded[rows, 1].sum(axis=0)
            train[rows] = -(df * variation).sum(axis=1) / self.w.sum()
        components = np.zeros((self.size, 2, DIM))
        np.add.at(components, self.idx, np.stack([evaluation, train], axis=1) @ MIX.T)
        np.testing.assert_allclose(components.sum(axis=0), 0., atol=1.e-11)
        return components

    def allocation(self, full=False):
        """Distinguish errors for directions in each interval at a given reference."""
        profiles, _ = self.train(np.ones(len(self.n)))
        model = self.expanded * profiles[1 - self.fold, None]
        error = self.field - model
        if full:
            error -= self.expanded * (error.sum(axis=2) / self.sums)[:, :, None]
        direct = self.keep / (self.sums - self.hits)[:, :, None] - 1. / self.sums[:, :, None]
        value = np.average(error * direct, axis=0, weights=self.w) @ MIX.T
        diff = value[0] - value[1]
        np.testing.assert_allclose(diff.sum(axis=0), self.literal(np.ones(self.size))[2], atol=1.e-10)
        return np.concatenate([value, diff[None]])


def multipliers(components, fold, reps=99999):
    """Stratified multiplier check on the linearized aggregate, including the fit."""
    x = np.zeros_like(components)
    for flag in [0, 1]:
        k = fold == flag
        x[k] = (components[k] - components[k].mean(axis=0)) * np.sqrt(k.sum() / (k.sum() - 1.))
    vectors = x.sum(axis=1)
    sigma = np.linalg.norm(vectors, axis=0)
    parts = np.linalg.norm(x, axis=0)
    covariance = np.sum(x[:, 0] * x[:, 1], axis=0)
    np.testing.assert_allclose(sigma**2, (parts**2).sum(axis=0) + 2. * covariance, atol=1.e-15)
    rng = np.random.default_rng(813267)
    max_stat = []
    for start in range(0, reps, 1600):
        sign = 2. * rng.integers(2, size=(min(reps - start, 1600), len(x)), dtype=np.int8) - 1.
        max_stat.append(abs(sign @ vectors / sigma).max(axis=1))
    return sigma, parts, covariance, np.concatenate(max_stat)


def verify(d, data, rows):
    base = np.ones(d.size)
    direct = d.literal(base)
    groups = t.blocks(data, t.model(data), (6, 0))
    obs, _, loo, _ = t.resample(groups, reps=8)
    diff = abs(direct[:3].T - obs[2, 2, :, 0]).max(axis=1)
    np.testing.assert_allclose(direct[:3].T, obs[2, 2, :, 0], atol=1.e-12)
    influence = d.influences()
    loo_delta = np.zeros(DIM)
    gradient = np.zeros(DIM)
    pos = [0, 0]
    saved = []
    step = 1.e-3
    for i, tag in enumerate(d.f):
        direction = np.zeros(d.size)
        direction[i] = 1.
        check = d.literal(base - direction)
        saved.append(check)
        ref = loo[tag][pos[tag], 2, 2, :, 0]
        pos[tag] += 1
        loo_delta = np.maximum(loo_delta, abs(check[:3].T - ref).max(axis=1))
        upper = d.literal(base + step * direction)
        lower = d.literal(base - step * direction)
        num = (upper[2] - lower[2]) / (2. * step)
        gradient = np.maximum(gradient, abs(num - influence[i].sum(axis=0)))
    if loo_delta.max() > 1.e-11 or gradient.max() > 1.e-10:
        raise ValueError('deletion or gradient audit')
    saved = np.array(saved)
    crude_se = np.sqrt(sum((np.sum(d.f == k) - 1) * np.var(saved[d.f == k, 4], axis=0)
                           for k in range(2)))
    se, split, cov, maxima = multipliers(influence, d.f)
    q = np.quantile(maxima, .95, method='higher')
    for j, term in enumerate(t.TERMS):
        value = direct[2, j]
        p = (1 + np.count_nonzero(maxima >= abs(value / se[j]))) / (len(maxima) + 1.)
        rows['audit'].append(dict(term=term, discrepancy=value, max_full=diff[j],
              max_delete=loo_delta[j], max_gradient=gradient[j], applications=split[0, j],
              training=split[1, j], covariance=cov[j], se=se[j], critical=q,
              lower=value - q * se[j], upper=value + q * se[j], adjusted=p,
              incidence=direct[3, j], incidence_error=direct[4, j], incidence_se=crude_se[j]))


def by_bin(d, data, layer, rows):
    intervals = list(data.edges) + ['tail']
    for full in [False, True]:
        value = d.allocation(full=full)
        for k, pop in enumerate(t.h.POP):
            for i, edge in enumerate(intervals):
                rows['allocation'].append(dict(layer=layer, sample=pop, edge=edge,
                    reference='full' if full else 'tail', **dict(zip(t.TERMS, value[k, i], strict=True))))
    for k, pop in enumerate(t.h.POP[:2]):
        for i, edge in enumerate(intervals[:-1]):
            for j, obs in [(0, 'aperture'), (3, 'center')]:
                # Hit-count weighting within population. Same reference as the estimator.
                by = np.column_stack([d.n[:, k, i], d.field[:, k, i, j]])
                b, x = t.s.r.combine(d.idx, by)
                n, y = x.sum(axis=0)
                ratio = y / n
                keep = (y - x[:, 1]) / (n - x[:, 0])
                se = np.sqrt(sum(((d.f == code).sum() - 1) * np.var(keep[d.f == code])
                                 for code in [0, 1]))
                rows['observed'].append(dict(layer=layer, obs=obs, sample=pop, edge=edge,
                                            n=int(n), value=ratio, se=se))


def run():
    data = t.inputs()
    rows = {key: [] for key in ['audit', 'allocation', 'observed']}
    for j, layer in enumerate(t.m.LAYERS):
        direct = Direct(data, j)
        if not j:
            verify(direct, data, rows)
        by_bin(direct, data, layer, rows)
    for key, out in rows.items():
        write_csv(t.s.m.ROOT / 'results' / ('radio_transport_' + key + '.csv'), pd.DataFrame(out))
    print(pd.DataFrame(rows['audit']).to_string(index=False))


if __name__ == '__main__':
    run()
