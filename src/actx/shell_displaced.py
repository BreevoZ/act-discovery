"""Z19b. Common-support displacement with frozen external velocity estimates."""
from contextlib import nullcontext
from pathlib import Path
from time import monotonic
import json
import numpy as np
from . import shell_data as d,shift_stream as ss,sky_shifts as sky,shift_plate as sp
from . import range_data,ilc_cov
from .compact import signature
from .pair_reference import cached,check_inputs

BASE=d.BASE/'controls'
ORDER=['red_high','red_low','blue_high','boss_low']


def verify_sky():
    """Independent local checksums, no network fallback."""
    check_inputs(['tsznull','cib4','y4'])
    records=json.loads(range_data.MANIFEST.read_text())
    for key in ['bb_header','bb_equator']:
        if range_data.sha(range_data.local(key))!=records[key]['sha256']:
            raise ValueError('range checksum')
    print('verified four local maps',flush=True)


def regenerate(a,source,block,gram,total,center):
    xyz,k,by=source
    ii=by[block]
    out,_,_=d.k.evaluate(d.k.coords(a),xyz[ii],k[ii])
    raw=(out[:,0]*d.weights('primary')).sum(axis=(1,2))
    u,_=d.residual(a,raw[:,None])
    x=u[:,0]
    coeff=d.vector('cross','primary')
    np.testing.assert_allclose(x@x,coeff@gram@coeff,rtol=1.e-10,atol=1.e-10)
    expected=np.einsum('p,pfr->rf',coeff,total)[:2,[0,3,1,2]]
    np.testing.assert_allclose(np.einsum('n,nrf->rf',x,center),expected,rtol=1.e-9,atol=1.e-8)
    return x/np.sqrt(x@x/len(x))


def compute(b,a,q,z,center,valid,strict):
    np.testing.assert_allclose(z[:,0],center,rtol=7.e-8,atol=5.e-9)
    np.testing.assert_array_equal(strict[:,0],a.strict.values)
    n,y=ss.reduce_plate(z,q,valid,strict)
    return dict(block=b,n=n,y=y,mx=abs(z[:,0]-center).max(axis=(0,1)),
                sq=((z[:,0]-center)**2).sum(axis=(0,1)),size=len(a),sky=valid.sum())


def prepare(name):
    tag,other,_=d.SAMPLES[name]
    full=d.d.vd.sample(tag)
    foot,clear=sky.load(tag,full)
    a,group,ids,_=d.targets(name)
    valid=(foot[ids]>0)&(clear[ids]>0)
    strict=valid&(clear[ids]==2)
    center=d.apertures(name,ids).reshape(len(ids),len(d.FIELDS),len(d.RADII))
    center=center[:,[0,3,1,2],:2].transpose(0,2,1)
    src=d.sources(other)
    return full,a,group,ids,valid,strict,center,src


def collect():
    start=monotonic()
    plate=None
    plate_key=None
    checked=False
    for name,moments,_ in d.collect(ORDER):
        tag=d.SAMPLES[name][0]
        if tag=='lrg' and plate_key is None:
            plate_key=signature(sp.path('lrg'))
        if tag!='lrg':
            plate=None
        identity=signature(Path(__file__),Path(d.__file__),Path(ss.__file__),Path(sky.__file__),
                Path(sp.__file__),Path(ilc_cov.__file__),d.version(tag),sky.filename(tag),
                plate_key if tag=='lrg' else 'stream',name,ss.OFFSETS,sp.R,sp.FIELDS)
        blocks=moments['block']
        paths=[BASE/name/f'{b}.npz' for b in blocks]
        pending=any(not p.exists() for p in paths)
        if pending:
            full,a,group,ids,valid,strict,center,src=prepare(name)
            if tag=='lrg' and plate is None:
                plate=sp.apertures('lrg',full)
            if tag!='lrg' and not checked:
                verify_sky()
                checked=True
        entries=[]
        with (ilc_cov.strips() if pending and tag!='lrg' else nullcontext()) as maps:
            for i,(b,path) in enumerate(zip(blocks,paths)):
                gram=moments['gram'][i,0]
                total=moments['total'][i,0]
                key=signature(identity,int(b),gram,total)
                def build():
                    j=group[b]
                    tab=a.iloc[j]
                    q=regenerate(tab,src,b,gram,total,center[j])
                    z=(plate[ids[j]] if tag=='lrg' else ss.block_plate(*maps[:3],tab,valid[j],4))
                    return compute(b,tab,q,z,center[j],valid[j],strict[j])
                record=cached(path,key,build)
                if record['block']!=b or record['size']!=moments['nt'][i,0]:
                    raise ValueError('bad region')
                entries.append(record)
                if pending and (i+1)%24==0:
                    print(name,i+1,len(blocks),round(monotonic()-start,1),flush=True)
        result=d.stack(entries)
        print(name,len(blocks),result['size'].sum(),'max',result['mx'].max(axis=0),
              'elapsed',round(monotonic()-start,1),flush=True)
        yield name,result


if __name__=='__main__':
    for _ in collect():
        pass
