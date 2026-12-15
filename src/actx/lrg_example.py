"""One selected Z144 projection, for illustration only.

Use the native ACT pixels and their exact disk and annulus membership.
Tabulate offsets and the difference from the area-weighted annulus mean.
"""
from contextlib import ExitStack

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from . import geometry as geo, lrg_orbit_sums, microwave_extract as im
from .compact import ROOT, write_csv


def example(site):
    # Do not select on the aperture value or radio flux.
    keep = ((site["tag"] < 2) & (site["dz"] == 2) & site["no_public_spec"] &
            site["one"] & site["radio"] & (site["comp"] >= 3) & (site["r"] >= 1.) &
            (site["n_orbit"] == 16))
    choices = np.flatnonzero(keep)
    if not len(choices):
        return None, 0
    return int(choices[np.argmax(site["score"][choices])]), len(choices)


def contrast(positions, dec, value, clear):
    radius = abs(positions)
    disk = radius <= 2.1
    annulus = (radius > 2.1) & (radius <= np.sqrt(2.)*2.1)
    if not clear[disk | annulus].all() or not np.isfinite(value[clear]).all():
        raise ValueError("bad pixel inside the aperture")
    area = np.cos(np.deg2rad(dec))
    background = np.average(value[annulus], weights=area[annulus])
    diff = value-background
    measured = np.average(diff[disk], weights=area[disk])
    return diff, measured, np.where(disk, 1, np.where(annulus, -1, 0)), area


def measure(ra, dec):
    """Open existing FITS files read-only. All array accesses are local."""
    header = fits.getheader(im.x.raw("y4"))
    wcs = WCS(header)
    x0, y0 = wcs.world_to_pixel_values(ra, dec)
    j, i = np.mgrid[-14:15, -17:18]
    x = (int(np.rint(x0))+i) % im.NX
    y = int(np.rint(y0))+j
    if y.min() < 0 or y.max()+1 >= im.NY:
        raise ValueError("field near declination edge")
    alpha, delta = wcs.pixel_to_world_values(x, y)
    offsets = geo.vector(ra, dec, alpha, delta)
    mask = WCS(fits.getheader(im.x.raw("sources4")))
    xm, ym = mask.world_to_pixel_values(alpha, delta)
    np.testing.assert_allclose(ym, y+.5, rtol=0., atol=1.e-7)
    np.testing.assert_array_equal(np.rint(xm).astype(int) % im.NX, x)
    with ExitStack() as stack:
        masks, maps = im.images(stack)
        value = maps[0][y, x].astype(float)*1.e6
        good = np.ones_like(value, dtype=bool)
        for pos in [(y, x), (y+1, x)]:
            good &= (masks[0][pos] > .99) & (masks[1][pos] == 128) & (masks[2][pos] == 128)
    diff, f, zone, area = contrast(offsets, delta, value, good)
    frame = pd.DataFrame(dict(i=i.ravel(), j=j.ravel(), west=offsets.real.ravel(),
                              north=offsets.imag.ravel(), zone=zone.ravel(), area=area.ravel(),
                              dy=np.where(good, diff, np.nan).ravel()))
    return f, frame


def run():
    site = lrg_orbit_sums.fetch()
    index, eligible = example(site)
    if index is None:
        print("No eligible sightline")
        return
    head = {k: site[k][index] for k in ("ra", "dec", "z", "cra", "cdec", "zc", "score",
                                        "r", "comp", "u", "center")}
    f, field = measure(head["ra"], head["dec"])
    offset = geo.vector(head["ra"], head["dec"], head["cra"], head["cdec"])
    error = abs(f-site["actual"][index, 0])
    if error > 1.e-8 or abs(abs(offset)-head["r"]) > 1.e-7:
        raise ArithmeticError("selection and measurement disagree")
    head.update(eligible=eligible, west=offset.real, north=offset.imag, contrast=f,
                pixel_difference=error)
    write_csv(ROOT / "results/lrg_example_site.csv", pd.DataFrame([head]))
    write_csv(ROOT / "results/lrg_example_field.csv", field)
    print(head)


if __name__ == "__main__":
    run()
