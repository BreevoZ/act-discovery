"""Z22. Measure patch-annihilating velocity products on original target catalogs."""
from pathlib import Path
from time import monotonic
from collections import namedtuple
import numpy as np
from . import shell_data as d,patch_velocity as px
from .compact import signature
from .pair_reference import cached

BASE=d.d.vd.FOLDER/'compact'/'patch_velocity'
SAMPLES=['original']+list(d.SAMPLES)
SLOT=[0,1,2,1,2]
UNION=[0,2,4]
POOLS=['original','red','reverse']
FIELDS=['B','T','cib4','y4','triple']
COUNTS=['n','patches','singletons','rank','exposure','retained','patch_power','max_weight','absolute','fourth']
WAVE_GRIDS=[-1]+[j for j,(s,o) in enumerate(px.GRIDS) if o==0 or s==15.]
M=len(px.GRIDS)
P=len(SAMPLES)
F=len(FIELDS)
CHUNK=8
Input=namedtuple('Input','tab by ids sky old src')


def reference():
    """Freeze the cells and aperture products from Z1 and Z19."""
    z=d.d.load('lrg')
    result={'original':{b:(z['n'][:,i],z['sums'][:,i,1,:,:2]) for i,b in enumerate(z['block'])}}
    for name,a,_ in d.collect():
        w=d.vector('cross','primary')
        expected=np.einsum('c,bmcfr->bmfr',w,a['total'][...,:2])
        rms=np.sqrt(np.einsum('c,bcd,d->b',w,a['gram'][:,0],w)/a['nt'][:,0])
        result[name]={b:(a['nt'][i],expected[i]/rms[i]) for i,b in enumerate(a['block'])}
    return result


def prepare(ref):
    src={}
    samples={}
    full={}
    for j,tag in enumerate(['lrg','elg','cmass']):
        tab=d.d.vd.sample(tag)
        ids=np.arange(len(tab))
        old=d.d.vp.load(tag,tab)['score'][:,0] if tag=='lrg' else None
        sky=d.apertures('red_high' if j==0 else 'blue_high' if j==1 else 'boss_low',ids)
        sky=np.ascontiguousarray(sky.reshape(len(ids),F,-1)[:,:,:2])
        src[tag]=d.sources(tag)
        full[tag]=tab,sky
        if j==0:
            samples['original']=Input(tab,tab.groupby('block').indices,ids,sky,old,None)
    for name,(target,other,window) in d.SAMPLES.items():
        tab,sky=full[target]
        lo,hi=d.WINDOW[window]
        ids=np.flatnonzero((tab.z.values>lo)&(tab.z.values<hi))
        sub=tab.iloc[ids].reset_index(drop=True)
        samples[name]=Input(sub,sub.groupby('block').indices,ids,sky,None,src[other])
        if target=='lrg' and not set(ref[name]).issubset(ref['original']):
            raise ValueError('LRG union')
    # The two red target windows are strict subsets of the original LRG rows.
    if np.intersect1d(samples['red_low'].ids,samples['red_high'].ids).size:
        raise ValueError('target overlap')
    return samples


def cell(a,key,ref):
    j=a.by[key]
    group=a.tab.iloc[j]
    sky=a.sky[a.ids[j]]
    if a.src is None:
        q=a.old[j]
    else:
        xyz,labels,by=a.src
        i=by[key]
        out,_,_=d.k.evaluate(d.k.coords(group),xyz[i],labels[i])
        raw=(out[:,0]*d.weights('primary')).sum(axis=(1,2))
        value,_=d.residual(group,raw[:,None])
        q=value[:,0]/np.sqrt(np.mean(value**2))
    use=group.strict.to_numpy(bool)
    expected,old=ref
    np.testing.assert_array_equal([len(j),use.sum()],expected)
    for m,mask in enumerate([np.ones(len(j),bool),use]):
        np.testing.assert_allclose(np.einsum('i,ifr->fr',q[mask],sky[mask]),old[m],
                                   rtol=1.e-8,atol=1.e-7)
    return group,sky,q


def area(key,ref,inputs):
    data=np.zeros((2,P,M,len(COUNTS)))
    products=np.zeros((2,P,M,2,F,2))
    gram=np.zeros((2,M,3,3))
    wave=np.zeros((P,len(WAVE_GRIDS),len(px.WAVE),px.DIRECTIONS,2))
    cells={s:cell(inputs[s],key,ref[s][key]) for s in SAMPLES if key in ref[s]}
    for m in range(2):
        # A common patch index for all roles, region by region.
        index=[]
        for j,(width,off) in enumerate(px.GRIDS):
            size=(round(360./width)+int(off>0))**2
            index.append((np.zeros(size),np.zeros((size,3))))
        for i,s in enumerate(SAMPLES):
            if s not in cells:
                continue
            tab,sky,q=cells[s]
            if m:
                use=tab.strict.to_numpy(bool)
                if not use.any():
                    continue
                tab,sky,q=tab.iloc[use],sky[use],q[use]
            z=px.design(tab)
            q0,_=px.residual(z,q)
            if not m:
                np.testing.assert_allclose(q0,q,atol=1.e-8,rtol=1.e-9)
            pos=px.unit_position(tab,key)
            components={-1:q0}
            before=q0@q0
            start=q0@sky.reshape(len(q0),-1)
            last=before
            for j,(width,off) in enumerate(px.GRIDS):
                group,k=px.patch(pos,width,off)
                r,n,v,patch,rank=px.project(z,q0,group,k)
                power=r@r
                if not off:
                    if power>last+1.e-8*len(q0):
                        raise ArithmeticError('refinement increases exposure')
                    last=power
                if j in WAVE_GRIDS:
                    components[j]=r
                count,total=index[j]
                if i in UNION:
                    count+=n
                total[:,SLOT[i]]+=v
                data[m,i,j]=[len(q0),(n>0).sum(),(n==1).sum(),rank,before,power,patch,
                             abs(r).max(),np.sum(abs(r)),np.sum(r**4)]
                y=r@sky.reshape(len(r),-1)
                products[m,i,j]=np.stack([start,y]).reshape(2,F,2)
            if not m:
                plane=px.fourier(d.k.coords(tab)[:,:3])
                wave[i]=(np.stack([components[j] for j in WAVE_GRIDS])@plane).reshape(wave.shape[1:])
        for j,(count,total) in enumerate(index):
            ok=count>0
            if abs(total[~ok]).max(initial=0.)>1.e-10 or count.sum()!=data[m,UNION,j,0].sum():
                raise ArithmeticError('missing target in joint design')
            field=total[ok]/count[ok,None]
            gram[m,j]=field.T@total[ok]
            np.testing.assert_allclose(field.T@(field*count[ok,None]),gram[m,j],atol=1.e-10)
    return dict(block=key,info=data,totals=products,gram=gram,wave=wave)


def version():
    return signature(Path(__file__),Path(px.__file__),Path(d.__file__),Path(d.k.__file__),
             Path(d.k.__file__).with_suffix('.cpp'),Path(d.linear.__file__),
             *[d.version(tag) for tag in ['lrg','elg','cmass']],SAMPLES,SLOT,UNION,
             px.GRIDS,px.SEED,px.WAVE,px.DIRECTIONS,WAVE_GRIDS)


def collect():
    start=monotonic()
    stamp=version()
    inputs=None
    index=cached(BASE/'cells.npz',stamp,lambda:encode(reference()))
    ref=decode(index)
    blocks=np.array(sorted(set().union(*[set(row) for row in ref.values()])))
    basis=signature(stamp,*[index[k] for k in sorted(index)])
    batches=[]
    for j in range(0,len(blocks),CHUNK):
        chunk=blocks[j:j+CHUNK]
        marker=signature(basis,chunk)
        def build():
            nonlocal inputs
            if inputs is None:
                inputs=prepare(ref)
            return d.stack([area(k,ref,inputs) for k in chunk])
        row=cached(BASE/f'block_{j:04d}.npz',marker,build)
        np.testing.assert_array_equal(row['block'],chunk)
        batches.append(row)
        if inputs is not None:
            print('patch',j+len(chunk),'of',len(blocks),'regions',round(monotonic()-start,1),flush=True)
    out={k:np.concatenate([r[k] for r in batches]) for k in batches[0]}
    for i,name in enumerate(SAMPLES):
        keep=np.isin(blocks,index[f'{i}_block'])
        np.testing.assert_array_equal(out['info'][keep,:,i,0,0],index[f'{i}_n'])
        np.testing.assert_allclose(out['totals'][keep,0,i,0,0],index[f'{i}_old'][:,0],atol=1.e-7,rtol=1.e-8)
    print('validated N',out['info'][:,0,:,0,0].sum(axis=0),'elapsed',round(monotonic()-start,1),flush=True)
    return out


def encode(ref):
    values={}
    for i,key in enumerate(SAMPLES):
        b=sorted(ref[key])
        values[f'{i}_block']=np.array(b)
        values[f'{i}_n']=np.stack([ref[key][k][0] for k in b])
        values[f'{i}_old']=np.stack([ref[key][k][1] for k in b])
    return values


def decode(z):
    return {key:{b:(n,t) for b,n,t in zip(z[f'{i}_block'],z[f'{i}_n'],z[f'{i}_old'])}
            for i,key in enumerate(SAMPLES)}


if __name__=='__main__':
    collect()
