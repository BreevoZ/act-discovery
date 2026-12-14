"""Z136. Size and power exercises for the projected shape statistic."""
import numpy as np
import pandas as pd
from scipy.stats import chi2

from . import tail_rank as r
from .compact import ROOT, write_csv

SEED = 5434107
REPS = 20000
CASES = dict(zero=[0., 0., 0., 0.], weak=[.05, .3, .15, .9], shared=[1., 6., .5, 3.],
             opposite=[2., 1., -6., -3.], vertical=[0., 5., 0., 3.],
             modest=[1., 3., 2., 0.], different=[1., 6., 4., 0.], strong=[2., 9., 6., 1.])
TRUE = np.kron([[1., .4], [.4, 1.]], [[1., -.48], [-.48, 1.]])


def matrices(rng, count, df, cov):
    """Normal sample covariance by Bartlett decomposition. Zero df means known."""
    if not df:
        return np.broadcast_to(cov, (count, 4, 4))
    if df < 4:
        raise ValueError('too few degrees of freedom')
    a = np.tril(rng.normal(size=(count, 4, 4)), -1)
    for j in range(4):
        a[:, j, j] = np.sqrt(rng.chisquare(df-j, size=count))
    z = np.linalg.cholesky(cov) @ a
    return (z @ z.transpose(0, 2, 1)) / df


def approximation(x, cov, angles):
    """Minimum on a grid is an upper bound to the true minimum."""
    n = np.stack([-np.sin(angles), np.cos(angles)], axis=0)
    def project(s):
        return s.reshape(len(x), 4) @ np.einsum('ij,kj->ikj', n, n).reshape(4, -1)
    a, b, c = project(cov[:, :2, :2]), project(cov[:, 2:, 2:]), project(cov[:, :2, 2:])
    u, v = x[:, :2] @ n, x[:, 2:] @ n
    return np.min((u*u*b + v*v*a - 2.*u*v*c)/(a*b-c*c), axis=1)


def run(reps=REPS):
    rng = np.random.default_rng(SEED)
    rows = []
    for df in [0, 234, 20]:
        error = rng.normal(size=(reps, 4)) @ np.linalg.cholesky(TRUE).T
        sample = matrices(rng, reps, df, TRUE)
        for name, vector in CASES.items():
            m = np.array(vector)
            same = np.isclose(m[0]*m[3]-m[1]*m[2], 0.)
            direction = np.arctan2(m[1], m[0])
            angles = np.r_[np.arange(360)*np.pi/360., direction]
            x = m + error
            chunks = []
            for i in range(0, reps, 512):
                chunks.append(approximation(x[i:i+512], sample[i:i+512], angles))
            stat = np.concatenate(chunks)
            # The exact solver on a subsample must always improve on the upper bound.
            exact = [r.profile(x[j], sample[j], check=False)[0]['minimum'] for j in range(80)]
            gap = stat[:80] - exact
            if gap.min() < -1.e-8:
                raise AssertionError('orientation grid')
            for dim in [2, 4]:
                rate = (stat > chi2.ppf(.95, dim)).mean()
                rows.append(dict(case=name, null=same, df=df, critical_dof=dim, repeats=reps,
                       fraction=rate, se=np.sqrt(rate*(1.-rate)/reps), max_gap=gap.max(),
                       q95=np.quantile(stat, .95)))
    frame = pd.DataFrame(rows)
    print(frame[frame.critical_dof == 2].pivot(index='case', columns='df', values='fraction'))
    write_csv(ROOT/'results'/'tail_shape_simulation.csv', frame)


if __name__ == '__main__':
    run()
