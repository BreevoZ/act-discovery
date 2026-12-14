"""Z137b. Test projected curvature at observed block sizes by signed perturbations."""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from . import tail_regions as r, tail_shape_simulation as sim
from .compact import write_csv

REPS = 19999
SEED = 871651


def influences(block):
    v = block.reshape(len(block), 3, 5).sum(axis=1)
    keep = v[:, 0] > 0.
    a = v[keep]
    if len(a) < 6:
        raise ValueError('sparse footprint')
    share = a[:, 0] / a[:, 0].sum()
    mean = a[:, 1:].sum(axis=0) / a[:, 0].sum()
    score = a[:, 1:] / a[:, 0].sum() - share[:, None] * mean
    np.testing.assert_allclose(score.sum(axis=0), 0., atol=1.e-13)
    return share, mean, score


def common(x, cov):
    """GLS projection onto the rank-one model at the minimizing line orientation."""
    stats = r.rank.profile(x, cov)[0]
    theta = np.deg2rad(stats['angle'])
    matrix = np.kron(np.eye(2), np.array([[-np.sin(theta), np.cos(theta)]]))
    fitted = x - cov @ matrix.T @ np.linalg.solve(matrix @ cov @ matrix.T, matrix @ x)
    np.testing.assert_allclose(matrix @ fitted, 0., atol=1.e-12)
    np.testing.assert_allclose((x-fitted) @ np.linalg.solve(cov, x-fitted), stats['minimum'], atol=1.e-8)
    return fitted, theta, stats


def recentered(w, score, signs):
    # The first term is constant for Rademacher multipliers.
    if not np.isin(signs, [-1, 1]).all():
        raise ValueError('not signed perturbations')
    u = signs @ score
    g = signs @ (w[:, None]*score)
    t = np.einsum('ni,nj->nij', u, g)
    variation = score.T @ score - t - t.transpose(0, 2, 1) + (w@w)*np.einsum('ni,nj->nij', u, u)
    return u, variation * (len(w)/(len(w)-1.))


def experiment(w, x, h, lever, key, rows, seed=SEED, reps=REPS):
    if lever:
        h = h / np.sqrt(1.-w)[:, None]
    cov = (h.T @ h) * len(w)/(len(w)-1.)
    fit, theta, stats = common(x, cov)
    rng = np.random.default_rng(seed)
    signs = 2*rng.integers(2, size=(reps, len(w)), dtype=np.int8) - 1
    noise, sample = recentered(w, h, signs)
    eig = np.linalg.eigvalsh(sample)
    ok = eig[:, 0] > 1.e-10*eig[:, -1]
    angles = np.r_[np.arange(360)*np.pi/360., theta]
    if ok.mean() < .99:
        raise ValueError('degenerate sign experiment')
    noise, sample = noise[ok], sample[ok]
    meta = dict(**key, lever=lever, blocks=len(w), effective=1./(w@w), peak=w.max(),
                observed=stats['minimum'], orientation=stats['angle'], draws=ok.sum(), lost=(~ok).sum())
    for label, target in [('zero', x*0.), ('fitted', fit), ('observed', x)]:
        v = target+noise
        grid = np.concatenate([sim.approximation(v[i:i+512], sample[i:i+512], angles)
                               for i in range(0, len(v), 512)])
        direct = sim.approximation(v, sample, np.array([theta]))
        if (grid > direct+1.e-7).any():
            raise ArithmeticError('grid misses fitted line')
        exact = np.array([r.rank.profile(v[j], sample[j], check=False)[0]['minimum'] for j in range(48)])
        if (grid[:48] < exact-1.e-7).any():
            raise ArithmeticError('continuous minimum')
        for degree in [2, 4]:
            crit = chi2.ppf(.95, degree)
            rate = (grid > crit).mean()
            rows.append(dict(**meta, scenario=label, degree=degree,
                   rejection=rate, se=np.sqrt(rate*(1.-rate)/len(grid)), fixed=(direct > crit).mean(),
                   p95=np.quantile(grid, .95), p99=np.quantile(grid, .99),
                   exceed=(1.+(grid >= stats['minimum']).sum())/(len(grid)+1.),
                   gap=(grid[:48]-exact).max()))


def run():
    d = r.s.fetch()
    levels = 2*d['blocks']
    raw = r.table(d).reshape(len(levels), -1)
    rows = []
    for grid in [(6, 0), (24, 0), (24, 12)]:
        for j, block in enumerate(r.z.collapse(levels, grid, raw)):
            w, x, h = influences(block)
            key = dict(width=grid[0], offset=grid[1], area=r.AREAS[j])
            for lever in [False, True]:
                experiment(w, x, h, lever, key, rows, seed=SEED + 256*grid[0]+2*grid[1]+j)
    frame = pd.DataFrame(rows)
    write_csv(r.z.ROOT/'results'/'tail_signs.csv', frame)
    a = frame[(frame.degree == 2) & (frame.scenario == 'fitted')]
    print(a[['width','offset','area','lever','blocks','effective','observed','rejection','fixed','exceed']].to_string(index=False))


if __name__ == '__main__':
    run()
