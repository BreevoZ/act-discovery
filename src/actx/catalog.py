"""Read official FITS tables in-place, without unpacking archives into the tree."""
from contextlib import contextmanager
import io
import tarfile
from astropy.io import fits
from .fetch import raw


@contextmanager
def table(key):
    file = raw(key)
    if file.suffix == '.tgz':
        with tarfile.open(file) as tar:
            item, = [m for m in tar if m.isfile() and m.name.lower().endswith('.fits')]
            assert item.size < 150_000_000
            file = io.BytesIO(tar.extractfile(item).read())
    with fits.open(file, memmap=False) as hdus:
        yield hdus[1].data


if __name__ == '__main__':
    for k in ('act','xray','morph','opt'):
        if raw(k).exists():
            with table(k) as t:
                print(k, len(t), ' '.join(t.names))


def r500_arcmin(z, r500):
    from astropy.cosmology import FlatLambdaCDM
    return r500 / FlatLambdaCDM(H0=70, Om0=.3).kpc_proper_per_arcmin(z).value


def id_match(ids, other):
    """Map DETUID to row. Reject missing and ambiguous keys instead of guessing by position."""
    import numpy as np
    lookup = {str(v): i for i,v in enumerate(other)}
    if len(lookup) != len(other):
        raise ValueError('Duplicate DETUID')
    return np.array([lookup[str(v)] for v in ids], dtype=int)
