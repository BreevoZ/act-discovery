"""Z140. Concentrate two additional ACT angular windows independently of galaxy values."""
from math import factorial
import numpy as np
import pandas as pd

from . import tail_window as w
from .compact import write_csv

BANDS = dict(mid=(16, 3500, 7000), high=(36, 11500, 16500))
STEPS = 1 << 17


def write(name, rows):
    write_csv(w.ROOT/'results'/('tail_transfer_'+name+'.csv'), pd.DataFrame(rows))


def windows():
    return {tag: w.design(n, low=low, high=high) for tag, (n,low,high) in BANDS.items()}


def hermite_bound(kernel, steps=STEPS):
    """Cubic Hermite interpolation in cap area. Endpoint bounds on fourth derivatives."""
    if steps < 1:
        raise ValueError('step count')
    # |d^4 P_j(1-2x) / dx^4| maximized at the ends for each j separately.
    bound = sum(abs(c)*factorial(j+4)/(24*factorial(j-4)) for j,c in enumerate(kernel.coeff) if j >= 4)
    return bound/(384.*steps**4)


def interpolation(kernel, steps=STEPS):
    x = np.linspace(0., 1., steps+1)
    g = kernel(x)
    deriv = -2.*w.lg.legval(1.-2.*x, w.lg.legder(kernel.coeff))/steps
    return np.column_stack([g, deriv])


def hermite(table, x):
    if np.any((x < 0.) | (x > 1.)):
        raise ValueError('invalid area')
    x = x*(len(table)-1)
    i = np.minimum(x.astype(int), len(table)-2)
    u = x-i
    v = 1.-u
    return table[i, 0]*(1.+2.*u)*v*v + table[i+1, 0]*(1.+2.*v)*u*u + (
        table[i, 1]*v - table[i+1, 1]*u)*u*v


def normalizer(kernel, tag):
    entries = interpolation(kernel)
    grid = np.r_[0., 1., .5, np.linspace(0., 1., 310103), np.linspace(0., 3./STEPS, 151)]
    exact = kernel(grid)
    approx = hermite(entries, grid)
    bound = hermite_bound(kernel)
    error = abs(exact-approx).max()
    if error > bound+1.e-10 or bound > 1.e-8:
        raise ArithmeticError('cubic interpolation')
    return dict(tag=tag, steps=STEPS, bound=bound, checked=len(grid), numerical=error)


def run():
    data = {k:[] for k in ['windows','integration','profiles','sampling','coefficients','modes','interpolation']}
    ell = np.arange(w.MAX_L+1)
    ideal = w.aperture_response(ell)
    energy21 = 2.*w.FRACTION/np.sin(2.1*w.ARCMIN/2.)**2
    for tag, kernel in dict(broad=w.design(), **windows()).items():
        n, low, high = BANDS.get(tag, (16,500,3000))
        order = 224
        response, pol = w.transform(kernel, order=order)
        p = w.multipole_energy(response, kernel.energy)
        inside = p[low:high+1].sum()
        np.testing.assert_allclose(inside, kernel.eigenvalues[0], atol=1.e-8)
        _, z = w.integral_positive(kernel.coeff)
        zeros = np.sort(2.*np.arcsin(np.sqrt(.5*(1.-z)*w.FRACTION))/w.ARCMIN)
        for label, value, power in [(tag, response, p)]+(
                [('disk21',ideal,w.multipole_energy(ideal, energy21))] if tag == 'broad' else []):
            data['windows'].append(dict(tag=label, degree=n if label == tag else np.nan,
                band_low=low, band_high=high, band=power[low:high+1].sum(), peak=np.argmax(abs(value)),
                energy=kernel.energy if label == tag else energy21,
                gap=kernel.eigenvalues[0]-kernel.eigenvalues[1] if label==tag else np.nan,
                zeros=len(zeros) if label == tag else 1, first=zeros[0] if label == tag else 2.1,
                below500=power[:500].sum(), beyond3000=1.-power[:3001].sum(),
                beyond4000=1.-power[:4001].sum(), beyond11000=1.-power[:11001].sum(),
                beyond17000=1.-power[:17001].sum(), beyond40000=1.-power.sum()))
            data['modes'].extend(dict(tag=label, ell=i, response=value[i], cumulative=pct)
                    for i,pct in zip(ell[:20001:25], power.cumsum()[:20001:25], strict=True))
            profiles, coef = w.profiles(value, pol, order)
            data['profiles'].extend(dict(tag=label, **u) for u in profiles)
            if label == tag:
                d, pts = w.survey(kernel, value, coef, profiles)
                for name, cutoff, _ in w.MODELS:
                    rows = [u for u in pts if u['model']==name]
                    data['sampling'].append(dict(tag=tag, model=name, edge=cutoff,
                            minrel=min(u['relative'] for u in rows), maxrel=max(u['relative'] for u in rows),
                            maxsampling=max(abs(u['sampling']) for u in rows),
                            maxabs=max(abs(u['response']-next(z['response'] for z in profiles
                                                    if z['model']==name and z['width']==1.6)) for u in rows),
                            maxmode=max(u['error'] for u in d if u['ell'] <= cutoff)))
        data['integration'].extend(dict(tag=tag, **row) for row in w.integral_check(kernel, response))
        data['coefficients'].extend(dict(tag=tag, degree=i, value=u) for i,u in enumerate(kernel.coeff))
        data['interpolation'].append(normalizer(kernel, tag))
    for k, rows in data.items():
        write(k, rows)
    print(pd.DataFrame(data['windows']).to_string(index=False))
    print(pd.DataFrame(data['interpolation']).to_string(index=False))


if __name__ == '__main__':
    run()
