"""Two paired bivariate changes. Test membership in a common one-dimensional subspace."""
import numpy as np
from numpy.polynomial import polynomial as P
from scipy.optimize import minimize_scalar
from scipy.stats import chi2

LEVEL = chi2.ppf(.95, 2)


def scaled(x, covariance):
    x = np.asarray(x, dtype=float)
    v = np.asarray(covariance, dtype=float)
    if x.shape != (4,) or v.shape != (4, 4) or not np.isfinite(x).all() or not np.isfinite(v).all():
        raise ValueError('invalid data')
    np.testing.assert_allclose(v, v.T, atol=1.e-15)
    w = np.repeat(np.sqrt(np.maximum(0., np.diag(v).reshape(2, 2).mean(axis=1))), 2)
    if np.any(w <= 0.):
        raise ValueError('no variation')
    y, c = x/w, v/np.outer(w, w)
    if np.linalg.eigvalsh(c)[0] < 1.e-10:
        raise ValueError('degenerate covariance')
    return y, c


def quadratic(a):
    return np.array([a[0, 0], a[0, 1]+a[1, 0], a[1, 1]])


def polynomial(x, matrix):
    """Coefficients in ascending powers of t, with test normal (1,t)."""
    a = quadratic(matrix[:2, :2])
    b = quadratic(matrix[2:, 2:])
    c = quadratic(matrix[:2, 2:])
    u, v = x[:2], x[2:]
    num = (np.convolve(np.convolve(u, u), b) + np.convolve(np.convolve(v, v), a)
           - 2.*np.convolve(np.convolve(u, v), c))
    den = np.convolve(a, b) - np.convolve(c, c)
    return num, den


def grid(x, covariance, angle):
    """Pointwise chi-square for lines at angle theta, modulo pi."""
    n = np.stack([-np.sin(angle), np.cos(angle)], axis=-1)
    def project(s):
        return ((n @ s)*n).sum(axis=-1)
    u, v = n@x[:2], n@x[2:]
    a, b, c = project(covariance[:2, :2]), project(covariance[2:, 2:]), project(covariance[:2, 2:])
    return (u*u*b + v*v*a - 2.*u*v*c)/(a*b - c*c)


def real_roots(p):
    s = max(abs(p))
    if s == 0.:
        return np.empty(0)
    roots = P.polyroots(P.polytrim(p/s, 1.e-14))
    return np.clip(roots.real[(abs(roots.imag) < 1.e-7) & (abs(roots.real) <= 1.+1.e-10)], -1., 1.)


def candidates(x, v, critical=LEVEL):
    # Two overlapping charts avoid roots close to infinity. Always consider the joins.
    tests = [0., np.pi/4., np.pi/2., 3.*np.pi/4.]
    boundary = [0., np.pi]
    for swapped in [False, True]:
        perm = [1, 0, 3, 2] if swapped else [0, 1, 2, 3]
        n, d = polynomial(x[perm], v[np.ix_(perm, perm)])
        slope = np.convolve(P.polyder(n), d) - np.convolve(n, P.polyder(d))
        # The degree seven coefficient is identically zero.
        def angle(t):
            return ((-np.arctan(t)) if swapped else (np.pi/2.+np.arctan(t))) % np.pi
        tests.extend(angle(real_roots(slope[:7])))
        boundary.extend(angle(real_roots(n-critical*d)))
    return np.asarray(tests), np.unique(boundary)


def profile(value, covariance, check=True, critical=LEVEL):
    x, v = scaled(value, covariance)
    theta, ends = candidates(x, v, critical)
    q = grid(x, v, theta)
    angle = theta[q.argmin()]
    stat = max(0., q.min())
    if check:
        # Independent dense scan and a continuous minimization in the best grid cell.
        step = np.pi/4096.
        sub = np.arange(4096)*step
        loc = sub[grid(x, v, sub).argmin()]
        fit = minimize_scalar(lambda a: grid(x, v, a), bounds=(loc-step, loc+step),
                              method='bounded', options={'xatol': 1.e-13})
        np.testing.assert_allclose(fit.fun, stat, atol=1.e-7, rtol=1.e-8)
        projection = np.kron(np.eye(2), np.array([-np.sin(angle), np.cos(angle)])[None])
        residual = projection @ x
        w = projection @ v @ projection.T
        np.testing.assert_allclose(residual @ np.linalg.solve(w, residual), stat, atol=1.e-8)
    inside = grid(x, v, .5*(ends[1:]+ends[:-1])) <= critical
    segments = np.column_stack([ends[:-1][inside], ends[1:][inside]])
    info = dict(minimum=stat, angle=np.rad2deg(angle), upper_p=chi2.sf(stat, 2),
                condition=np.linalg.cond(v), critical=critical,
                degrees=np.rad2deg(np.diff(ends)[inside].sum()))
    return info, np.rad2deg(segments)


def radius(x, draws, cov):
    """Quadratic form in full dimension, bounding every projected form."""
    a = draws - x
    return np.sum(np.linalg.solve(cov, a.T).T*a, axis=1)
