"""Z141. Checked ACT CAR synthesis, spherical aperture clearance and angular matching."""
from contextlib import ExitStack
import gzip
import json
import tarfile
import numpy as np
import ducc0
from astropy.io import fits

from . import tail_window_sums as a, tail_transfer_sums as q

s, im, w = a.s, a.im, a.w
maps, L = s.maps, s.maps.L
LIMIT = 3000
FWHM = 1.6
KEYS = ['mv', 'tt', 'pol', 'curl', 'diff', 'mv_raw', 'mv_800', 'mv_1500']


def load_alm(handle, maximum=LIMIT):
    with fits.open(handle, memmap=False) as hd:
        if hd[1].header['TUNIT1'] != 'l*l+l+m+1':
            raise ValueError('alm units')
        col = hd[1].data
        return L.index_alm(col['index'], col['real'], col['imag'], maximum)


def release():
    """Stream tagged ACT v1 data with a distinct harmonic limit and no archive extraction."""
    src = maps.raw('lensing')
    if maps.sha(src) != json.loads((maps.DATA/'checksums.json').read_text())['lensing']['sha256']:
        raise ValueError('lensing archive integrity')
    manifest = json.loads(maps.MANIFEST.read_text())
    mask_names = [maps.member(k,'mask') for k in maps.KEYS.values()]
    if len({manifest[name]['sha256'] for name in mask_names}) != 1:
        raise ValueError('different lensing masks')
    wanted = {maps.member(k,kind):(name,kind) for name,k in maps.KEYS.items() for kind in ('filter','alm')}
    wanted[mask_names[0]] = ('mv','mask')
    sky = {}
    with gzip.open(src,'rb') as stream, tarfile.open(fileobj=stream,mode='r|',bufsize=2**20) as arc:
        for m in arc:
            name = m.name.removeprefix('./')
            if name not in wanted:
                continue
            group = wanted[name]
            if group in sky:
                raise ValueError('duplicate member')
            with maps.read_verified(arc, m, manifest[name]) as h:
                sky[group] = load_alm(h) if group[1]=='alm' else maps.decode(h, group[1])
    if sky.keys() != set(wanted.values()):
        raise ValueError('absent member')
    for key in maps.KEYS:
        modes = sky[key, 'filter'][:LIMIT+1]
        np.testing.assert_array_equal(modes[:,0], np.arange(LIMIT+1))
        np.testing.assert_array_equal(modes[2:,1], 1.)
    print('verified lensing v1', len(sky), 'items up to', LIMIT, flush=True)
    return sky


def available(ram):
    """Refuse a large synthesis if other programs are using the memory."""
    with open('/proc/meminfo') as f:
        n = next(int(line.split()[1])*1024 for line in f if line.startswith('MemAvailable:'))
    if n < ram*2**30:
        raise MemoryError('insufficient available RAM for next short-lived map')
    return n


def full_caps(mask, where, radius=w.RADIUS*w.ARCMIN, nside=4096):
    """Sufficient coverage, padding each cap by the maximum HEALPix pixel radius."""
    hp = ducc0.healpix.Healpix_Base(nside,'RING')
    if mask.shape != (12*nside*nside,) or mask.dtype != bool or not 0. < radius < .2:
        raise ValueError('HEALPix geometry')
    if not np.isfinite(where).all() or where.shape != (len(where), 2):
        raise ValueError('centers')
    limit = radius + hp.max_pixrad()
    prefix = np.empty(len(mask)+1, np.int32)
    prefix[0] = 0
    np.cumsum(~mask, dtype=np.int32, out=prefix[1:])
    keep = np.empty(len(where), bool)
    for j, loc in enumerate(where):
        ranges = hp.query_disc(loc, limit)
        keep[j] = len(ranges)>0 and np.all(prefix[ranges[:,0]] == prefix[ranges[:,1]])
    return keep


def check_mask(sky, ra, dec, keep):
    """Brute-force the actual CAR pixels at a subset of centers, including mask edges."""
    ids = np.unique(np.r_[np.linspace(0,len(ra)-1,251,dtype=int), np.flatnonzero(~keep)[:50],
                         np.flatnonzero(keep)[:50]])
    pos = a.science_xy(ra[ids], dec[ids])
    j, i = np.mgrid[-31:32, -41:42]
    count = 0
    rejects = 0
    for k,(x,y,d) in zip(ids,pos,strict=True):
        u,v = np.rint(x)+i, np.rint(y)+j
        lon, lat = ((21600.-u)/120.)%360., (v-7559.5)/120.
        use = abs(a.cl.geo.vector(ra[k],dec[k],lon,lat)) <= w.RADIUS
        loc = L.loc(lon[use], lat[use])
        ok = maps.valid(sky,loc)
        if keep[k]:
            if not ok.all():
                raise ArithmeticError('uncovered CAR pixel')
            count += len(ok)
        else:
            rejects += int(ok.all())
    return np.array([len(ids), keep[ids].sum(), count, rejects])


def coeff(sky, name):
    """Apply the same beam convention to all, plus explicitly labelled sensitivities."""
    if name not in KEYS:
        raise ValueError('unknown reconstruction')
    ell, x = sky[name.split('_')[0], 'alm']
    suffix = {'mv_800':'low','mv_1500':'main'}.get(name)
    taper = L.taper(suffix) if suffix else np.ones(LIMIT+1)
    maximum = len(taper)-1
    if name != 'mv_raw':
        taper *= w.harmonic_filter(np.arange(maximum+1), FWHM, maximum, 0.)
    sel = ell <= maximum
    return x[sel]*taper[ell[sel]], maximum


def synthesize(x, maximum, start, stop):
    """Equatorial CAR with reversed longitude and latitude indices on output."""
    if not (0 <= start < stop <= im.NY and 1 <= maximum <= LIMIT and
            x.shape == ((maximum+1)*(maximum+2)//2,) and np.isfinite(x).all()):
        raise ValueError('ring input')
    size = stop-start
    y = np.arange(stop-1,start-1,-1,dtype=float)
    theta = .5*np.pi-im.STEP*(y-7559.5)
    vals = ducc0.sht.synthesis(alm=x[None],spin=0,lmax=maximum,theta=theta,
           nphi=np.full(size,im.NX,dtype=np.uintp), phi0=np.full(size,np.pi+im.STEP),
           ringstart=np.arange(size,dtype=np.uintp)*im.NX,nthreads=L.WORKERS)[0]
    return vals.reshape(size,im.NX)[::-1,::-1]


def audit(field, x, maximum, start, direct=False):
    n = len(field)
    rng = np.random.default_rng(126779)
    row = np.r_[rng.integers(0,n,size=250),0,n-1,0,n-1,0,n-1]
    col = np.r_[rng.integers(0,im.NX,size=250),0,0,im.NX-1,im.NX-1,21600,21600]
    where = L.loc(((21600.-col)/120.)%360.,(row+start-7559.5)/120.)
    ref = L.synth(x, where, maximum, epsilon=1.e-10)
    sampled = field[row,col]
    np.testing.assert_allclose(ref, sampled, atol=1.2e-7, rtol=0.)
    error = 0.
    if direct:
        err = s.direct(x, maximum, where[-6:])
        np.testing.assert_allclose(err, sampled[-6:], atol=1.e-7, rtol=0.)
        error = max(abs(err-sampled[-6:]))
    return np.array([maximum, len(where), max(abs(ref-sampled)), 6 if direct else 0, error,
                max(abs(sampled.astype('>f4').astype(float)-sampled))])

def native(sky, ra, dec, counts, window):
    """Two sequential groups of four sky planes. Release all arrays after reduction."""
    available(12.)
    order = np.argsort(dec,kind='stable')
    p = a.science_xy(ra[order],dec[order])
    start, stop = int(p[:,1].min())-36, int(p[:,1].max())+37
    if not (0 <= start < stop <= im.NY and stop-start < 7300):
        raise ValueError('unexpected range of sky rows')
    p[:,1] -= start
    out = np.empty((len(order),len(KEYS)))
    checks = []
    with ExitStack() as stack:
        _, layers = im.x.load(stack)
        masks = [m[start:stop] for m in layers]
        for j in (0,4):
            planes = []
            for key in KEYS[j:j+4]:
                available(7.)
                x, l = coeff(sky, key)
                ring = synthesize(x,l,start,stop)
                checks.append(audit(ring,x,l,start,direct=(key=='mv')))
                planes.append(np.ascontiguousarray(ring, dtype='>f4'))
                del ring, x
                print('in-memory rings', key, stop-start, flush=True)
            val = a.evaluate(p, window, planes, masks)
            np.testing.assert_array_equal(val[:,4], counts[order])
            np.testing.assert_array_equal(val[:,5], 0.)
            out[order,j:j+4] = val[:, :4] / im.SCALES
            del planes
    return out, np.stack(checks)


def analytic(sky, ra, dec, window):
    x, l = coeff(sky, 'mv')
    response = w.transform(window, l, order=192)[0]
    ell = sky['mv','alm'][0]
    return L.synth(x*response[ell], L.loc(ra, dec), l, epsilon=1.e-10)
