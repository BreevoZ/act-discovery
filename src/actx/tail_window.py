"""Z138. A smooth compensated spherical aperture concentrated in a common y band."""
from dataclasses import dataclass

import numpy as np
import pandas as pd
from numpy.polynomial import legendre as lg
from scipy.linalg import null_space
from scipy.special import roots_legendre, eval_legendre
from scipy.integrate import quad

from .compact import ROOT, write_csv

RADIUS = 15.
DEGREE = 16
LOW, HIGH = 500, 3000
ARCMIN = np.pi/10800.
FRACTION = np.sin(RADIUS*ARCMIN/2.)**2
MAX_L = 40000
WIDTHS = [1.6, 3., 6., 10.]
MODELS = [('full', MAX_L, 0.), ('standard', 17000, 0.), ('single', 11000, 0.),
          ('three', 4000, 0.), ('smooth', 4000, .2)]
TEST_L = np.array([0, 50, 100, 200, 350, 500, 800, 1000, 1250, 1500, 1700, 1900, 2100,
                   2400, 2700, 3000, 3200, 3500, 3800, 4000, 4500, 5000, 6000, 8000,
                   10000, 11000, 12000, 15000, 17000, 19500, 21000])


def nodes(count):
    x, w = roots_legendre(count)
    return .5*(1.-x), .5*w


def integral_positive(coeff):
    primitive = lg.legint(coeff)
    z = lg.legroots(coeff)
    roots = sorted(u.real for u in z if abs(u.imag) < 1.e-7 and -1.+1.e-6 < u.real < 1.)
    sections = .5*np.diff(lg.legval(np.array([-1., *roots, 1.]), primitive))
    np.testing.assert_allclose(sections.sum(), 0., atol=5.e-13)
    return np.maximum(sections, 0.).sum(), np.array(roots)


@dataclass
class Window:
    coeff: np.ndarray
    eigenvalues: np.ndarray

    def __call__(self, x):
        if np.any(np.asarray(x) < 0.):
            raise ValueError('negative area coordinate')
        return np.where(np.asarray(x) <= 1., lg.legval(1.-2.*x, self.coeff), 0.)

    @property
    def energy(self):
        return np.sum(self.coeff**2 / (1.+2.*np.arange(len(self.coeff))))


def design(degree=DEGREE, order=160, low=LOW, high=HIGH, fraction=FRACTION):
    """Constrained concentration in a finite orthonormal basis, before sampling sky."""
    if not 3 <= degree < order or not (0 <= low < high) or not 0. < fraction < 1.:
        raise ValueError('invalid aperture')
    x, w = nodes(order)
    j = np.arange(1, degree+1)
    norm = np.sqrt(2.*j+1.)
    basis = lg.legvander(1.-2.*x, degree)[:, 1:] * norm
    np.testing.assert_allclose(basis.T @ (basis*w[:, None]), np.eye(degree), atol=2.e-11)
    # At x=1 the argument is -1. The value and x derivative are independent constraints.
    edge = (-1.)**j * norm
    null = null_space(np.stack([edge, edge*j*(j+1.)]))
    ell = np.arange(low, high+1)
    pol = lg.legvander(1.-2.*fraction*x, high)[:, low:]
    kernel = pol.T @ ((w[:, None]*basis) @ null)
    operator = (kernel.T * (fraction*(2.*ell+1.))) @ kernel
    a, b = np.linalg.eigh(.5*(operator+operator.T))
    coeff = np.r_[0., norm * (null @ b[:, -1])]
    if coeff.sum() < 0.:
        coeff = -coeff
    scale, _ = integral_positive(coeff)
    result = Window(coeff/scale, a[::-1])
    if not (result(0.) > 0.) or max(abs(result.eigenvalues)) > 1.+5.e-9:
        raise ArithmeticError('invalid concentration')
    np.testing.assert_allclose([result(1.), lg.legval(-1., lg.legder(result.coeff))], 0., atol=1.e-10)
    return result


def transform(window, maxl=MAX_L, order=210):
    x, w = nodes(order)
    pol = lg.legvander(1.-2.*FRACTION*x, maxl)
    return (w * window(x)) @ pol, pol


def harmonic_filter(ell, fwhm, maximum, roll):
    sigma = fwhm*ARCMIN/np.sqrt(8.*np.log(2.))
    weight = np.exp(-.5*ell*(ell+1.)*sigma**2)
    edge = (ell <= maximum).astype(float)
    if roll:
        u = np.clip((ell-(1.-roll)*maximum)/(roll*maximum), 0., 1.)
        edge = .5*(1.+np.cos(np.pi*u))
    return edge*weight


def profiles(response, pol, order):
    """Spherical Gaussian flux fixed as the high-frequency limit changes."""
    x, w = nodes(order)
    ell = np.arange(len(response), dtype=float)
    basis = lg.legvander(1.-2.*x, 130)
    coef, rows = [], []
    for sigma in WIDTHS:
        power = (2.*ell+1.) * harmonic_filter(ell, sigma, MAX_L, 0.)
        for name, edge, roll in MODELS:
            coeff = (2.*ell+1.)*harmonic_filter(ell, sigma, edge, roll)/power.sum()
            value = response @ coeff
            if name == 'full':
                ref = value
            rows.append(dict(width=sigma, model=name, edge=edge, roll=roll,
                      peak=coeff.sum(), response=value, relative=value/ref-1.))
            # Exact spherical band sums at GL nodes, then approximate in area coordinate.
            px = pol @ coeff
            c = ((px*w) @ basis)*(1.+2.*np.arange(basis.shape[1]))
            np.testing.assert_allclose(basis@c, px, atol=2.e-8, rtol=0.)
            np.testing.assert_allclose(c.sum(), coeff.sum(), atol=3.e-8)
            coef.append(c)
    return rows, np.stack(coef)


def lattice(dec, u, v):
    """Native CAR pixel angles as local Cartesian components about a fractional center."""
    radius = RADIUS*ARCMIN
    step = .5*ARCMIN
    if abs(dec) > 35.:
        raise ValueError('declination bounds')
    size = int(np.ceil(radius/(step*np.cos(np.deg2rad(36.))))) + 2
    i, j = np.mgrid[-size:size+1, -size:size+1]
    lon = (i-u)*step
    dz = (j-v)*step
    d = np.deg2rad(dec)
    lat = d+dz
    h = np.sin(.5*dz)**2 + np.cos(d)*np.cos(lat)*np.sin(.5*lon)**2
    keep = h <= FRACTION
    east = np.cos(lat)*np.sin(lon)
    north = np.sin(dz)+2.*np.sin(d)*np.cos(lat)*np.sin(.5*lon)**2
    return h[keep]/FRACTION, np.cos(lat[keep]), east[keep], north[keep]


def native(window, x, area):
    raw = window(x)*area
    a, b = np.maximum(raw, 0.), np.maximum(-raw, 0.)
    if a.sum() <= 0. or b.sum() <= 0.:
        raise ValueError('missing lobe')
    return a/a.sum() - b/b.sum()


def orientation(x, east, north, alpha, ell=TEST_L):
    """Normalized rotated sectoral harmonic, real part at aperture center is 1."""
    z = 1.-2.*FRACTION*x + 1j*(np.cos(alpha)*east + np.sin(alpha)*north)
    return np.exp(np.asarray(ell)[:, None]*np.log(z))


def survey(window, response, coef, reference):
    """Fractional-pixel tests. Tabulate individual offsets and extremes over azimuth."""
    rows, pts = [], []
    for base in [-34.5, -20., 0., 22.5]:
        for u in np.arange(4)/4:
            for v in np.arange(4)/4:
                dec = base+.5/60.*v
                x, area, east, north = lattice(dec, u, v)
                raw = native(window, x, area)
                np.testing.assert_allclose([raw.sum(), abs(raw).sum()], [0., 2.], atol=1.e-13)
                grid = dict(dec=dec, u=u, v=v, pixels=len(x))
                angle = np.stack([orientation(x, east, north, a) @ raw for a in np.arange(8)*np.pi/8.])
                expected = response[TEST_L]
                for i, ell in enumerate(TEST_L):
                    val = angle[:, i]
                    rows.append(dict(**grid, ell=ell, target=expected[i], real_min=val.real.min(),
                         real_max=val.real.max(), abs_imag=max(abs(val.imag)), error=max(abs(val-expected[i]))))
                point = lg.legval(1.-2.*x, coef[:len(MODELS)].T) @ raw
                for j, (name, _, _) in enumerate(MODELS):
                    pts.append(dict(**grid, model=name, response=point[j],
                         relative=point[j]/point[0]-1., sampling=point[j]/reference[j]['response']-1.))
    return rows, pts


def multipole_energy(response, norm):
    ell = np.arange(len(response))
    return FRACTION*(2.*ell+1.)*response**2/norm


def convergence():
    rows = []
    for degree in (4, 6, 8, 10, 12, 14, DEGREE, 18, 20, 24):
        w = design(degree)
        response, _ = transform(w, 8000, 134)
        p = multipole_energy(response, w.energy)
        inside = p[LOW:HIGH+1].sum()
        np.testing.assert_allclose(inside, w.eigenvalues[0], atol=2.e-8)
        _, r = integral_positive(w.coeff)
        zeros = 2*np.arcsin(np.sqrt(.5*(1.-r)*FRACTION))/ARCMIN
        rows.append(dict(degree=degree, energy=w.energy, count=len(zeros), first=zeros.min(),
            central=w(0.), band=inside, second=w.eigenvalues[1], below=p[:LOW].sum(),
            high=p[HIGH+1:4001].sum(), beyond=1.-p[:4001].sum(), peak=np.argmax(abs(response))))
    return rows


def aperture_response(ell, radius=2.1):
    """A disk minus equal spherical area annulus on the continuous sky."""
    edge = 2.*np.sin(radius*ARCMIN/2.)**2
    x = np.array([1.-edge, 1.-2.*edge])
    p = lg.legvander(x, int(max(ell))+1)
    i = ell[ell > 0]
    integ = (p[:, i-1]-p[:, i+1])/(2.*i+1.)
    out = np.zeros(len(ell))
    out[ell > 0] = (2.*integ[0]-integ[1])/edge
    return out


def integral_check(w, response):
    rows = []
    for ell in [0, 500, 1200, 3000, 4000, 11000, 17000, 40000]:
        def exact(x):
            return w(x)*eval_legendre(ell, 1.-2.*FRACTION*x)
        other, error = quad(exact, 0., 1., epsabs=2.e-9, epsrel=2.e-9, limit=250)
        rows.append(dict(ell=ell, response=response[ell], direct=other, reported=error,
                         difference=other-response[ell]))
    if max(abs(r['difference']) for r in rows) > 8.e-9:
        raise ArithmeticError('integral discrepancy')
    return rows


def write(tag, rows):
    write_csv(ROOT/'results'/('tail_window_'+tag+'.csv'), pd.DataFrame(rows))


def run():
    w = design()
    order = 210
    response, pol = transform(w, order=order)
    power = multipole_energy(response, w.energy)
    ell = np.arange(len(power))
    np.testing.assert_allclose(power[LOW:HIGH+1].sum(), w.eigenvalues[0], atol=1.e-8)
    if power.sum() > 1.+1.e-8:
        raise ArithmeticError('Parseval mismatch')
    info, coef = profiles(response, pol, order)
    directions, points = survey(w, response, coef, info)
    conv = convergence()
    check = integral_check(w, response)
    # Preserve a compact sampling of the signed transfer, exact energy above each edge.
    ref = aperture_response(ell)
    use = np.unique(np.r_[np.arange(0, 20000, 25), np.arange(20000, MAX_L+1, 100), TEST_L])
    modes = dict(ell=ell[use], response=response[use], disk21=ref[use], power=power[use],
                 cumulative=power.cumsum()[use], remaining=(1.-power.cumsum())[use])
    write('multipoles', modes)
    write('coefficients', dict(degree=np.arange(len(w.coeff)), coefficient=w.coeff))
    for key, rows in [('profiles', info), ('directions', directions), ('native', points),
                      ('convergence', conv), ('integration', check)]:
        write(key, rows)
    print(pd.DataFrame(conv).query('degree==16').to_string(index=False))
    print(pd.DataFrame(info[:len(MODELS)]).to_string(index=False))
    print('direction worst at <=4000', max(a['error'] for a in directions if a['ell'] <= 4000))
    print('max relative sampling effect', max(abs(a['sampling']) for a in points))


if __name__ == '__main__':
    run()
