"""Z129. Matched radio summaries on the original and complementary DESI positions."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from scipy.spatial import cKDTree

from . import radio_marks as m
from .compact import signature, write_csv

t, a = m.t, m.a
s, z, d, b = a.s, a.z, a.d, a.b
o, audit = z.o, a.a.audit
POPS = ['A', 'I', 'E']
ELG = ['elg_ngc', 'elg_sgc']
NZ, NB = 64, 81
FLOW = ['scope', 'geometry', 'mask4', 'sources4', 'inpaint4', 'outside']


def write(key, rows):
    write_csv(s.m.ROOT / 'results' / ('radio_populations_' + key + '.csv'), pd.DataFrame(rows))


def whole_cap(y, height, radius, dy):
    """A complete latitude interval is required before enumerating native pixels."""
    margin = radius / (60. * abs(dy))
    return (y >= margin) & (y <= height - 1 - margin)


def population(tag):
    """A already has clear apertures. I starts at the Z58 optical table, E at DR1."""
    if tag == 'A':
        q, env, image, hits = s.g.inputs()
        return q, np.repeat(len(q), 5), (env, image, hits)
    if tag == 'I':
        sample, x = o.collect()
        take = x['index'][x['hist'].sum(axis=1) == 0]
        tab = sample.iloc[take].reset_index(drop=True)
        np.testing.assert_equal(len(tab), 7010)
        i = np.arange(len(tab))
    elif tag == 'E':
        b.pr.check_inputs(ELG)
        tab = o.vd.catalog('elg')
        ids = []
        for name in ELG:
            with fits.open(o.raw(name), memmap=True) as h:
                source = h[1].data
                good = ((source['Z'] > .8) & (source['Z'] < 1.6) & (source['WEIGHT'] > 0.))
                ids.append(source['TARGETID'][good].astype(np.int64))
        if len(np.unique(np.concatenate(ids))) != len(tab) or sum(map(len, ids)) != len(tab):
            raise ArithmeticError('ELG identifiers')
        i = np.flatnonzero((tab.dec.values >= -34.5) & (tab.dec.values < 23.))
        sky = SkyCoord(tab.ra.values[i], tab.dec.values[i], unit='deg')
        i = i[abs(sky.galactic.b.deg) > 20.]
    else:
        raise ValueError('unknown population')
    i = i[np.argsort(tab.dec.values[i], kind='stable')]
    flow = [len(tab), len(i)]
    for layer, r in zip(b.LAYERS, b.RADIUS, strict=True):
        hdr, prefix = o.vd.grid(layer)
        ra, dec = tab.ra.values[i], tab.dec.values[i]
        keep = o.pc.caps(prefix, hdr, ra, dec, r)
        del prefix
        # Audit membership with a second spherical calculation before filtering.
        check = np.unique(np.r_[np.linspace(0, len(i) - 1, 128, dtype=int),
                                np.argsort(abs(ra - 180.))[:8]])
        with fits.open(o.raw(layer), memmap=True, do_not_scale_image_data=True) as hd:
            im, coords = hd[0].data, WCS(hd[0].header)
            y = coords.world_to_pixel_values(ra[check], dec[check])[1]
            covered = whole_cap(y, im.shape[0], r, hd[0].header['CDELT2'])
            np.testing.assert_array_equal(keep[check[~covered]], False)
            inner = check[covered]
            if len(inner):
                _, bad = audit.p.direct(ra[inner], dec[inner], im, coords, r, cover=layer == 'mask4')
                np.testing.assert_array_equal(keep[inner], ~bad)
        i = i[keep]
        flow.append(len(i))
    return tab.iloc[i].reset_index(drop=True), np.array(flow), None


def grouping(radius, closest, number, cat):
    site = radius <= t.BINS[-1]
    token = np.full(len(site), NB - 1)
    v = closest[site]
    if np.any(v < 0) or np.any(number[site] < 1):
        raise ValueError('missing radio information')
    bright = np.searchsorted([5., 10., 20.], cat['flux'][v], side='right')
    token[site] = (np.searchsorted(t.BINS, radius[site]) * 8 + bright * 2 + (number[site] > 1))
    return token


def key(level, redshift, mark):
    bins = np.searchsorted(np.arange(41) / 20., redshift, side='right') - 1
    bins[redshift == .8] = NZ - 1   # exact edge not in the common open redshift interval
    if np.any((bins < 0) | (bins >= NZ) | (mark < 0) | (mark >= NB)):
        raise ValueError('invalid aggregation labels')
    return (level * NZ + bins) * NB + mark


def decode(code):
    group, mark = np.divmod(code, NB)
    level, redshift = np.divmod(group, NZ)
    return level, redshift, mark


def coincident(q):
    """Count E positions with any entry in the full DR1 parent LRG list."""
    lrgs = o.source()
    tree = cKDTree(o.rb.xyz(lrgs.ra.values, lrgs.dec.values))
    u = o.rb.xyz(q.ra.values, q.dec.values)
    distance, index = tree.query(u, distance_upper_bound=2. * np.sin(11. * d.im.ARCMIN / 120.), workers=3)
    use = np.isfinite(distance)
    sep = 60. * abs(o.geo.vector(q.ra.values[use], q.dec.values[use],
                       lrgs.ra.values[index[use]], lrgs.dec.values[index[use]]))
    return np.array([(sep <= r).sum() for r in [.001, 1., 10.]])


def build(tag, cat, tree, cluster, masks, maps, workers):
    q, flow, loaded = population(tag)
    print(tag, 'masked', len(q), flush=True)
    sep, err = s.distance(q.ra.values, q.dec.values, cluster)
    i = np.flatnonzero(sep > 10.)
    if loaded is not None:
        env, image, hits = loaded
        np.testing.assert_array_equal(np.ceil(sep * 60000.), env['cluster_mas'])
    q = q.iloc[i].reset_index(drop=True)
    overlap = coincident(q) if tag == 'E' else np.full(3, -1)
    ra, dec = q.ra.values, q.dec.values
    match = a.radio(ra, dec, cat, tree)
    checks = a.inspect(ra, dec, cat, match)
    mark = grouping(*match, cat)
    level = 2 * s.rs.sky_blocks(ra, dec) + q.deep.values
    code = key(level, q.z.values, mark)
    if loaded is not None:
        y = image[i]
        np.testing.assert_array_equal(hits['number'][i].sum(axis=1), match[-1])
    else:
        y = a.a.sample(ra, dec, masks, maps, workers)
    j = np.unique(np.r_[np.linspace(0, len(i) - 1, 256, dtype=int), np.argsort(abs(ra - 180.))[:16],
                        [np.argmin(abs(match[0] - edge)) for edge in t.BINS]])
    pixels = audit.w.pixels(ra[j], dec[j], masks, maps)
    np.testing.assert_allclose(pixels, y[j], atol=1.e-8, rtol=0.)
    k, raw = a.reduce(code, y)
    if raw[:, 0].sum() != len(q):
        raise ValueError('incorrect population count')
    return dict(group=k, sums=raw, audit=np.r_[checks, len(err), err.max(), len(j), abs(y[j] - pixels).max()],
                flow=np.r_[flow, len(q)], overlap=overlap)


def path(tag):
    if tag not in POPS:
        raise ValueError('unknown population')
    return b.BASE / ('populations_' + tag + '.npz')


def version(tag):
    module = [Path(k.__file__) for k in [a, t, s, z.p, d, d.im, s.c, o, o.vd, o.cd,
                                        o.pc, audit.p, audit.w]]
    extra = {'A': [d.PATH, z.p.PATH], 'I': [o.BASE / 'optical.npz'], 'E': []}
    digest = signature(Path(__file__), *module, *extra[tag], tag, t.BINS, b.pr.DATA / 'checksums.json',
                       b.pr.DATA / 'sources.json', z.p.rp.files.FILES['nvss'])
    return digest


def fetch(tag, create=None):
    here = path(tag)
    if not here.exists() and create is None:
        raise ValueError('run radio_populations_sums')
    result = b.pr.cached(here, version(tag), create)
    if result['sums'].shape != (len(result['group']), 9):
        raise ValueError('unexpected summary')
    return result


def align(items, levels, split=False, overlap=False):
    """Use all supplied populations in the same group and mark layout."""
    shape = (len(levels), 5 if split else 1, NB, 9)
    out = np.zeros(shape)
    for data in items:
        key0, redshift, mark = decode(data['group'])
        use = np.isin(key0, levels)
        if split or overlap:
            use &= (redshift >= 16) & (redshift <= 20)
        j = np.searchsorted(levels, key0[use])
        band = redshift[use] - 16 if split else np.zeros(len(j), int)
        np.add.at(out, (j, band, mark[use]), data['sums'][use])
    return out


def verify(data, items):
    base, n, sums = m.table(data, items, 'joint')
    raw = align([fetch('A')], base.levels)[:, 0]
    np.testing.assert_array_equal(raw[:, -1, 0], base.n[:, 0, -1])
    np.testing.assert_array_equal(raw[:, :-1, 0], n[:, 0].reshape(len(raw), -1))
    val = np.concatenate([sums[:, 0].reshape(len(raw), NB-1, 8),
                          base.sums[:, 0, -1].reshape(len(raw), 1, 8)], axis=1)
    np.testing.assert_allclose(raw[..., 1:], val, atol=1.e-7, rtol=1.e-10)
    return abs(raw[..., 1:] - val).max()


def run(rebuild=False):
    rows = []
    with ExitStack() as stack:
        if rebuild or any(not path(tag).exists() for tag in POPS):
            b.pr.check_inputs(b.LAYERS + d.MAPS)
            cat = z.p.raw()
            tree = cKDTree(o.rb.xyz(cat['ra'], cat['dec']))
            cluster = s.c.clusters()[1]
            masks, maps = d.im.images(stack)
            workers = stack.enter_context(ThreadPoolExecutor(max_workers=4))
        for tag in POPS:
            def create():
                return build(tag, cat, tree, cluster, masks, maps, workers)
            saved = fetch(tag, create)
            if rebuild:
                current = create()
                for k in saved:
                    np.testing.assert_array_equal(saved[k], current[k])
            checked, multi, err, nact, act, npix, pix = saved['audit']
            rows.append(dict(pop=tag, **dict(zip(FLOW, saved['flow'], strict=True)),
                keys=len(saved['group']), bytes=path(tag).stat().st_size,
                radio=checked, multiple=multi, arcsec=err, act_checks=nact, act_error=act,
                pixels=npix, pixel_error=pix, same=saved['overlap'][0], near1=saved['overlap'][1],
                near10=saved['overlap'][2], digest=signature(*saved.values())))
            print(rows[-1], flush=True)
    diff = verify(t.inputs(), a.combined())
    print('original galaxy comparison', diff, flush=True)
    if not rebuild:
        write('audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
