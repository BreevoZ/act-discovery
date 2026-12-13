"""Small independent restart units. Never publish an unfinished table or archive."""
from contextlib import contextmanager
from pathlib import Path
import hashlib
import os
import tempfile
import numpy as np

from .fetch import ROOT


def signature(*parts):
    h=hashlib.sha256()
    for p in parts:
        if isinstance(p,Path):
            with p.open('rb') as f:
                while chunk:=f.read(2**20):
                    h.update(chunk)
        elif isinstance(p,np.ndarray):
            a=np.ascontiguousarray(p)
            if a.dtype.hasobject:
                raise ValueError('Unsafe signature')
            h.update(repr((a.dtype.str,a.shape)).encode())
            h.update(a.view(np.uint8))
        else:
            h.update(repr(p).encode())
        h.update(b'\0')
    return h.hexdigest()


@contextmanager
def staging(dest):
    dest=Path(dest)
    dest.parent.mkdir(exist_ok=True,parents=True)
    if dest.is_symlink() or not dest.parent.resolve().is_relative_to(ROOT):
        raise ValueError('Unexpected output path')
    with tempfile.NamedTemporaryFile(dir=dest.parent,suffix='.partial',delete=False) as f:
        temp=Path(f.name)
        try:
            yield f
            f.flush()
            os.fsync(f.fileno())
            if f.tell()<=0:
                raise ValueError('Refusing empty file')
            f.close()
            os.replace(temp,dest)
            d=os.open(dest.parent,os.O_DIRECTORY|os.O_RDONLY)
            try:os.fsync(d)
            finally:os.close(d)
        finally:
            if temp.exists():
                temp.unlink()


def write_npz(dest,**arrays):
    if any(np.asarray(v).dtype.hasobject for v in arrays.values()):
        raise ValueError('Object arrays prohibited')
    with staging(dest) as f:
        np.savez(f,**arrays)


def write_csv(dest,frame):
    if frame.empty:
        raise ValueError('Empty table')
    with staging(dest) as f:
        f.write(frame.to_csv(index=False,float_format='%.12g').encode())
