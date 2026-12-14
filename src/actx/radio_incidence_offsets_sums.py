"""Z130b. Symmetric and random-direction NVSS controls under ACT endpoint masks."""
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord, angular_separation

from . import radio_incidence as z, radio_clearance as cl
from .compact import signature

p, t = z.p, z.t
s, a, b, o = p.s, p.a, p.b, p.o
EDGES = np.r_[t.BINS, 180, 210, 240, 300, 360]
SIZE = len(EDGES) + 1
DIST = 12.
CHUNK = 200000
CASES = ['center', 'raw', 'pair', 'west', 'east', 'anchor', 'weighted', 'isotropic',
         'geometry', 'holes']
TAGS = ['A', 'E'] + list(b.CAPS)
SEED = 991412


class Environment:
    def __init__(self):
        b.pr.check_inputs(b.LAYERS)
        self.masks = [cl.Mask(*o.vd.grid(layer)) for layer in b.LAYERS]
        cat = p.z.p.raw()
        self.nvss = cl.Nearby(cat['ra'], cat['dec'])
        act = s.c.clusters()[1]
        self.act = cl.Nearby(act.ra, act.dec)

    def survey(self, ra, dec):
        mask = cl.inside(ra, dec)
        i = np.linspace(0, len(ra)-1, min(128, len(ra)), dtype=int)
        gal = SkyCoord(ra[i], dec[i], unit='deg').galactic.b.deg
        np.testing.assert_array_equal(mask[i], (abs(gal) > 20.) & (dec[i] >= -34.5) & (dec[i] < 23.))
        layers, checks = [], 0
        for obj, radius in zip(self.masks, b.RADIUS, strict=True):
            good = obj.query(ra, dec, radius)
            checks += obj.compare(ra, dec, radius, good)
            layers.append(good)
        foot = mask & layers[0]
        holes = foot & layers[1] & layers[2]
        out = self.act.angles(ra, dec, 10.) > 10.
        return foot, holes, out, checks

    def radio(self, ra, dec):
        ang = self.nvss.angles(ra, dec, EDGES[-1] / 60.) * 60.
        return np.searchsorted(EDGES, ang)


def positions(tag):
    if tag in b.CAPS:
        b.pr.check_inputs([tag])
        x = p.z.position(tag)
        return x['ra'], x['dec'], x['w'], x['group'] // 2
    q = p.d.selected()[0] if tag == 'A' else p.population('E')[0]
    ra, dec = q.ra.values, q.dec.values
    level = 2 * s.rs.sky_blocks(ra, dec) + q.deep.values
    return ra, dec, q.weight.values, level


def histogram(n, group, bins, votes):
    key = SIZE * group + bins
    return np.bincount(key, weights=votes, minlength=n * SIZE).reshape(n, SIZE)


def shifts(ra, dec, rng):
    phi = rng.uniform(0., np.pi, size=len(ra))
    return [cl.parallel(ra, dec, DIST, sign) for sign in [-1, 1]] + [
            o.geo.destination(ra, dec, DIST, phi + off) for off in [0., np.pi]]


def collect(group, n, weight, central, displaced, masks):
    """Case, group, endpoint, nearest bin. The parallel pair is directed both ways."""
    if np.any(weight <= 0.) or not np.isfinite(weight).all():
        raise ValueError('target weights')
    result = np.zeros((len(CASES), n, 2, SIZE))
    ones = np.ones(len(group))
    denom = np.maximum(1., masks[0][2].astype(float) + masks[1][2])

    def add(case, end, vote):
        dest = result[CASES.index(case)]
        dest[:, 0] += histogram(n, group, central, vote)
        dest[:, 1] += histogram(n, group, end, vote)
    add('center', central, ones)
    for j, (end, (foot, holes, live)) in enumerate(zip(displaced, masks, strict=True)):
        if j >= 2:
            add('isotropic', end, live)
            continue
        add('raw', end, ones)
        add('geometry', end, foot)
        add('holes', end, holes)
        add('pair', end, live)
        add(['west', 'east'][j], end, live)
        add('anchor', end, live / denom)
        add('weighted', end, live * weight)
    np.testing.assert_allclose(result[:, :, 0].sum(axis=-1), result[:, :, 1].sum(axis=-1),
                               atol=1.e-7, rtol=1.e-12)
    return result

def build(tag, levels, env):
    ra, dec, weight, ids = positions(tag)
    use = np.flatnonzero(np.isin(ids, levels))
    stat = np.zeros((len(CASES), len(levels), 2, SIZE))
    rows, offset_error, audit = 0, 0., 0
    rng = np.random.default_rng(SEED + TAGS.index(tag))
    for start in range(0, len(use), CHUNK):
        i = use[start:start+CHUNK]
        _, clear, out, count = env.survey(ra[i], dec[i])
        np.testing.assert_array_equal(clear, True)
        audit += count
        i = i[out]
        x, y = ra[i], dec[i]
        g = np.searchsorted(levels, ids[i])
        rows += len(i)
        center = env.radio(x, y)
        displaced, masks = [], []
        for u, v in shifts(x, y, rng):
            sep = np.rad2deg(angular_separation(*map(np.deg2rad, [x, y, u, v]))) * 60.
            offset_error = max(offset_error, abs(sep - DIST).max())
            foot, clean, wide, count = env.survey(u, v)
            masks.append((foot, clean, clean & wide))
            audit += count
            displaced.append(env.radio(u, v))
        stat += collect(g, len(levels), weight[i], center, displaced, masks)
        if start % (5 * CHUNK) == 0:
            print(tag, start + len(out), '/', len(use), 'accepted', rows, flush=True)
    if offset_error > 1.e-8 or rows != stat[0, :, 0].sum():
        raise ArithmeticError('invalid displacements')
    return dict(levels=levels, stat=stat, audit=np.array([len(use), rows, audit, offset_error]))


def path(tag):
    if tag not in TAGS:
        raise ValueError('tag')
    return b.BASE / ('incidence_offsets_' + tag + '.npz')


def version(tag, levels):
    modules = [cl, cl.bm, cl.sb, o, o.geo, o.vd, o.pc, p, p.z, b, s, s.c, p.d, p.z.p]
    return signature(Path(__file__), cl.CPP, *[Path(module.__file__) for module in modules],
             tag, levels, EDGES, b.pr.DATA / 'checksums.json', b.pr.DATA / 'sources.json',
             p.z.p.rp.files.FILES['nvss'])


def fetch(tag, levels, create=None):
    if not path(tag).exists() and create is None:
        raise ValueError('run radio_incidence_offsets_sums')
    result = b.pr.cached(path(tag), version(tag, levels), create)
    np.testing.assert_array_equal(result['levels'], levels)
    if result['stat'].shape != (len(CASES), len(levels), 2, SIZE):
        raise ValueError('dimension')
    return result


def arrays(data):
    a, e, *rnd = [fetch(tag, data.levels)['stat'] for tag in TAGS]
    table = np.stack([a, e, sum(rnd)], axis=2)
    ref = p.align([p.fetch('E')], data.levels)[:, 0, :, 0]
    elg = np.column_stack([ref[:, :-1].reshape(len(ref), -1, 8).sum(axis=2), ref[:, -1]])
    old = np.stack([data.n[:, 0], elg, data.n[:, 1]], axis=1)
    center = table[0, :, :, 0]
    np.testing.assert_equal(EDGES[:len(t.BINS)], t.BINS)
    np.testing.assert_array_equal(center[..., :len(t.BINS)], old[..., :-1])
    np.testing.assert_array_equal(center[..., len(t.BINS):].sum(axis=-1), old[..., -1])
    np.testing.assert_array_equal(table[CASES.index('raw'), :, :, 0], 2 * center)
    np.testing.assert_array_equal(table[CASES.index('pair')],
                                 table[CASES.index('west')] + table[CASES.index('east')])
    return table


def run(rebuild=False):
    data = t.inputs()
    if rebuild or not all(path(k).exists() for k in TAGS):
        env = Environment()
    rows = []
    for tag in TAGS:
        def create():
            return build(tag, data.levels, env)
        saved = fetch(tag, data.levels, create)
        if rebuild:
            raw = create()
            for key in raw:
                np.testing.assert_array_equal(raw[key], saved[key])
        n, num, count, error = saved['audit']
        tab = saved['stat']
        rows.append(dict(sample=tag, eligible=n, sites=num, caps=count, distance_error=error,
                    pairs=tab[CASES.index('pair'), :, 0].sum(), anchors=tab[CASES.index('anchor'), :, 0].sum(),
                    isotropic=tab[CASES.index('isotropic'), :, 0].sum(),
                    size=path(tag).stat().st_size, digest=signature(*saved.values())))
        print(rows[-1], flush=True)
    arrays(data)
    if not rebuild:
        z.write('offsets_audit', rows)


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rebuild', action='store_true')
    run(parser.parse_args().rebuild)
