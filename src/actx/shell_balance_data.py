"""Z20. Local and withheld selection terms on exactly the Z19 targets and shells."""
from pathlib import Path
from time import monotonic
from collections import namedtuple
import numpy as np
from . import shell_data as d,shell_balance as b
from .compact import signature
from .pair_reference import cached,check_inputs

BASE=d.BASE/'balance'
MARKS=['odd','balanced','external','fine','even']
OPT=['oo','ee','oe','self','local','external','bb','xx','bx','variance','distinct',
     'positive','negative','common','eligible','one_side','pairs','abs_removed',
     'absent','strata','absent_weight','radial_weight']
Source=namedtuple('Source','xyz kind by cap lookup')


def source(tag):
    check_inputs([tag+'_'+side for side in ['ngc','sgc']])
    a=d.d.vd.catalog(tag)
    a['block']=d.d.vd.cells(a)
    a['chi']=d.linear.radial()(a.z.values)
    counts=a.groupby('block').north.nunique()
    if not (counts==1).all():
        raise ValueError('multi-cap cell')
    cap=a.groupby('block').north.first().to_dict()
    lookup={True:{},False:{}}
    for (north,kind),j in a.groupby(['north','kind']).indices.items():
        lookup[north][kind]=np.sort(a.chi.values[j])
    return Source(d.k.coords(a),a.kind.values,a.groupby('block').indices,cap,lookup)


def products(counts,mu,n):
    t=b.summary(counts,mu)
    a=dict(zip(b.FIELDS,t.T))
    o,e=a['odd'],a['even']
    u,x=a['balanced'],a['external']
    fields=[o*o,e*e,o*e,a['self'],u*e,x*e,u*u,x*x,u*x]+[a[key] for key in OPT[9:18]]
    totals=[v.sum() for v in fields]
    support=counts[...,0].sum(axis=-1)
    totals+=[np.count_nonzero(n==0),n.size,support[n==0].sum(),support.sum()]
    if len(OPT)!=len(totals):
        raise ArithmeticError('mark sum')
    return np.array(totals),a


def decomposition(t,src,block):
    idx=src.by[block]
    xy=src.xyz[idx]
    classes=src.kind[idx]
    key,fine=b.moments(t,xy,classes)
    lookup=src.lookup[src.cap[block]]
    sums=[]
    marks=[]
    for counts,edge in [(b.coarse(fine),d.k.EDGE),(fine,b.EDGE)]:
        ext,n=b.external(t[:,3],lookup,xy[:,3],classes,key,edge)
        detail,cols=products(counts,ext,n)
        marks.append(cols)
        sums.append(detail)
    c,f=marks
    for key in ('odd','even','self'):
        np.testing.assert_allclose(c[key],f[key],rtol=1.e-8,atol=1.e-10)
    return np.stack(sums),np.column_stack([c['odd'],c['balanced'],c['external'],f['balanced'],c['even']])


def region(a,block,src,sky,prior,idx):
    t=d.k.coords(a)
    terms,marks=map(np.stack,zip(*(decomposition(t,s,block) for s in src)))
    x=marks.transpose(1,0,2).reshape(len(a),-1)
    y,_=d.residual(a,x)
    g=y.T@y
    masks=[np.ones(len(a),bool),a.strict.to_numpy(bool)]
    total=np.stack([y[k].T@sky[k] for k in masks]).reshape(2,2,len(MARKS),len(d.FIELDS),len(d.RADII))
    rms=np.sqrt(np.diag(g)/len(a)).reshape(2,len(MARKS))
    if (rms<1.e-9).any():
        raise ArithmeticError('missing slope')
    # Reproduce every baseline optical norm and projected temperature numerator from the first method.
    for j,r in enumerate(d.REFERENCES):
        w=d.vector(r,'primary')
        raw=d.vector(r+'_raw')
        unprojected=prior['gram'][idx,0]
        np.testing.assert_allclose(terms[j,:,0],raw@unprojected@raw,rtol=1.e-9,atol=1.e-9)
        for k,v in [(0,w),(-1,d.vector(r+'_even'))]:
            np.testing.assert_allclose(rms[j,k]**2*len(a),v@unprojected@v,rtol=1.e-9,atol=1.e-9)
            np.testing.assert_allclose(total[:,j,k],np.einsum('a,mafr->mfr',v,prior['total'][idx]),
                                       rtol=1.e-8,atol=1.e-7)
    return dict(block=block,nt=np.array([k.sum() for k in masks]),opt=terms,gram=g,rms=rms,total=total)


def collect():
    start=monotonic()
    sources={}
    stamp=signature(Path(__file__),Path(b.__file__),Path(b.__file__).with_suffix('.cpp'),
                    Path(d.__file__),MARKS,OPT,b.EDGE)
    for name,z,_ in d.collect():
        key,other,_=d.SAMPLES[name]
        blocks=z['block']
        source_data=None
        records=[]
        for first in range(0,len(blocks),d.BATCH):
            chunk=blocks[first:first+d.BATCH]
            marker=signature(stamp,name,chunk,*(z[label][first:first+d.BATCH] for label in z))
            def build():
                nonlocal source_data
                if source_data is None:
                    for tag in (other,key):
                        if tag not in sources:
                            sources[tag]=source(tag)
                    a,by,ids,_=d.targets(name)
                    source_data=(a,by,d.apertures(name,ids),[sources[other],sources[key]])
                tab,by,sky,src=source_data
                return d.stack([region(tab.iloc[by[k]],k,src,sky[by[k]],z,first+i) for i,k in enumerate(chunk)])
            part=cached(BASE/name/f'block_{first:04d}.npz',marker,build)
            np.testing.assert_array_equal(part['block'],chunk)
            records.append(part)
            if source_data is not None and first%48==0:
                print(name,first+len(chunk),len(blocks),round(monotonic()-start,1),flush=True)
        out={k:np.concatenate([row[k] for row in records]) for k in records[0]}
        np.testing.assert_array_equal(z['nt'],out['nt'])
        print(name,'verified',int(out['nt'][:,0].sum()),'targets',flush=True)
        yield name,out


if __name__=='__main__':
    for _ in collect():
        pass
