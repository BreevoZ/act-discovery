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
