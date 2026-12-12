"""Read specific regular FITS and text data members by name. Never extract executable files or archive paths."""
import gzip
import hashlib
import json
import tarfile
from time import monotonic
from .fetch import DATA,DERIVED,raw,sha

VARIANTS=['baseline','cibdeproj','polonly','tonly','curl','diff_f150_f090']
FOLDER=DERIVED/'act_lensing'
NAMES={'mask':'mask_act_dr6_lensing_v1_healpix_nside_4096_{}.fits',
       'alm':'kappa_alm_data_act_dr6_lensing_v1_{}.fits',
       'noise':'N_L_kk_act_dr6_lensing_v1_{}.txt',
       'filter':'kappa_filter_act_dr6_lensing_v1_{}.txt'}


def path(key,kind):
    if key not in VARIANTS:
        raise ValueError(key)
    return FOLDER/NAMES[kind].format(key)


def unpack():
    source=raw('lensing')
    expected=json.loads((DATA/'checksums.json').read_text())['lensing']['sha256']
    if sha(source)!=expected:
        raise ValueError('Lensing archive checksum mismatch')
    FOLDER.mkdir(parents=True,exist_ok=True)
    want={f'maps/{k}/'+v.format(k):(k,m) for k in VARIANTS for m,v in NAMES.items()}
    manifest={}
    start=monotonic()
    block=2**20
    with gzip.open(source,'rb') as stream, tarfile.open(fileobj=stream,mode='r|',bufsize=block) as arc:
        for member in arc:
            name=member.name.removeprefix('./')
            if name not in want:
                continue
            k,m=want[name]
            if not member.isfile() or name in manifest or member.size>1_650_000_000:
                raise ValueError('Unexpected lensing member')
            dest=path(k,m)
            tmp=dest.with_suffix('.part')
            h=hashlib.sha256()
            with arc.extractfile(member) as f,tmp.open('wb') as out:
                while buf:=f.read(block):
                    h.update(buf)
                    out.write(buf)
            if tmp.stat().st_size!=member.size:
                raise RuntimeError('Short read from lensing release')
            tmp.replace(dest)
            manifest[name]=dict(bytes=member.size,sha256=h.hexdigest())
            print('Member',k,m,member.size,h.hexdigest()[:9],round(monotonic()-start,1),flush=True)
    if set(want)!=set(manifest):
        raise ValueError(f'Missing {sorted(set(want)-set(manifest))}')
    if manifest!=json.loads((DATA/'lensing_members.json').read_text()):
        raise ValueError('Lensing data member checksum mismatch')
    (FOLDER/'manifest.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')


if __name__=='__main__':
    unpack()
