"""Z68–69. Paired temperature products and y on the archived equatorial belt."""
from contextlib import ExitStack
from pathlib import Path
import json
import numpy as np
import pandas as pd
from astropy.io import fits
from . import radio_shell_data as s,blackbody as bb,range_data as ranges
from .compact import signature,write_csv

b,a,o,rs=s.b,s.a,s.o,s.rs
MAPS=['B','T','Y']
FEATURES=['small','main','inner','outer','perimeter','disk_far']
NR=len(s.RANGES)+1
PATH=s.ROOT.parent/'equator'/'nvss.npz'
MARGIN=19.5
CUTS=['main','all4','ten','border']
LO=np.r_[s.LO,np.searchsorted(s.LIMITS,3.)]
HI=np.r_[s.HI,np.searchsorted(s.LIMITS,4.)]


def write(key,rows):
    write_csv(o.ROOT/'results'/('radio_blackbody_'+key+'.csv'),pd.DataFrame(rows))


def verify():
    o.pr.check_inputs(b.b.b.LAYERS+['tsznull','y4'])
    records=json.loads(ranges.MANIFEST.read_text())
    for key in ['bb_header','bb_equator']:
        path=ranges.local(key)
        rec=records[key]
        if (not path.is_file() or path.is_symlink() or
            any(rec[k]!=v for k,v in ranges.RECORDS[key].items()) or
            path.stat().st_size!=rec['bytes'] or ranges.sha(path)!=rec['sha256']):
            raise ValueError('local ACT range '+key)
        print(key,rec['sha256'],flush=True)


def images(stack):
    w,im=bb.belt()
    masks,raw=s.im.images(stack)
    start=fits.getheader(o.raw('tsznull'))['CRPIX2']-w['CRPIX2']
    if start!=5160 or im.shape!=(4800,43200):
        raise ValueError('range')
    stack.callback(im._mmap.close)
    return masks,[im,raw[1],raw[0]],int(start)


def contrasts(v):
    """Six native contrasts on each map. Last interval is the 3–4 arcmin mean."""
    return np.stack([v[...,11]-v[...,12],v[...,14]-v[...,15],
          v[...,0]-v[...,1],v[...,5]-v[...,2],v[...,17]-v[...,16],
          v[...,14]-v[...,16]],axis=-1)


def sample(ra,dec,masks,images,first):
    i,x,y,area,edge,_=s.layout(ra,dec)
    if np.any(y<first) or np.any(y>=first+images[0].shape[0]):
        raise ValueError('belt truncation')
    ok,clean=s.im.masks_at(masks,x,y)
    if not (ok&clean).all():
        raise ValueError('applicable masks')
    code=i*len(s.EDGES)+edge
    def integral(v):
        count=np.bincount(code,v,minlength=len(ra)*len(s.EDGES)).reshape(len(ra),-1)
        c=np.zeros((len(ra),len(s.LIMITS)))
        c[:,1:]=np.cumsum(count,axis=1)
        return c[:,HI]-c[:,LO]
    norm=integral(area)
    if np.any(norm<=0.):
        raise ArithmeticError('empty shell')
    maps=[]
    for img,offset,f in zip(images,[first,0,0],[1.,1.,1.e6],strict=True):
        maps.append(integral(area*(img[y-offset,x].astype(float)*f))/norm)
    out=np.stack(maps,axis=1)
    if not np.isfinite(out).all():
        raise ArithmeticError('nonfinite map values')
    return out


def selection(data):
    keep,valid=a.selection(data,1)
    idx=np.flatnonzero(keep&(abs(data['dec'])<MARGIN))
    sel=b.clear(data['channel'][idx],1)
    np.testing.assert_equal(valid[idx],sel[:,1:])
    return idx,sel


def native(data,idx,sel):
    ra,dec=b.positions(data['ra'][idx],data['dec'][idx])
    out=np.zeros((len(idx),5,len(MAPS),NR))
    err=np.zeros((2,2))
    h,u=np.nonzero(sel)
    order=np.argsort(dec[h,u],kind='stable')
    with ExitStack() as stack:
        maps=images(stack)
        for start in range(0,len(order),1024):
            j=order[start:start+1024]
            pos=h[j],u[j]
            v=sample(ra[pos],dec[pos],*maps)
            out[pos]=v
            ref=data['field'][idx[h[j]],u[j],:2,:2]
            step=np.abs(contrasts(v[:,[2,1]])[:,:,:2]-ref).max(axis=0)
            err=np.maximum(err,step)
            if start%(256*1024)==0:
                print(start+len(j),len(order),flush=True)
    if np.any(err>data['rounding'][:2,:2]+1.e-9):
        raise ArithmeticError('previous apertures')
    return out,err


def gram(x,group,n):
    """Uncentered covariances with an explicit intercept, retaining control multiplicity."""
    q=np.column_stack([np.ones(len(x)),x.reshape(len(x),-1)])
    idx=np.argsort(group,kind='stable')
    start=np.r_[0,np.cumsum(np.bincount(group,minlength=n))]
    out=np.zeros((n,q.shape[1],q.shape[1]))
    for i in range(n):
        sub=q[idx[start[i]:start[i+1]]]
        out[i]=sub.T@sub
    return out


def average(field,mask):
    if not np.all(mask[:,0]) or (mask[:,1:].sum(axis=1)<2).any():
        raise ValueError('matched mask')
    weight=mask[:,1:]/mask[:,1:].sum(axis=1)[:,None]
    return np.stack([field[:,0],np.einsum('nk,nkmr->nmr',weight,field[:,1:])],axis=1)


def summarize(data,idx,mask,field):
    n=len(idx)
    band=np.searchsorted(b.BANDS,data['flux'][idx],side='right')-1
    stable=(data['neighbor'][idx]>3.)&(data['cluster'][idx]>10.)&(data['flux'][idx]<500.)
    cell=rs.sky_blocks(data['ra'][idx],data['dec'][idx])
    code=cell*32+band*2+stable
    key,group=np.unique(code,return_inverse=True)
    g=len(key)
    main=average(field,mask)
    strict=b.clear(data['channel'][idx],2)
    secure=strict[:,0]&(strict[:,1:].sum(axis=1)>=2)
    if (strict&~mask).any():
        raise ValueError('nested masks')
    values=np.zeros((g,len(CUTS),2,len(MAPS),NR))
    sizes=np.zeros((g,len(CUTS)),np.int64)
    for j,take in enumerate([np.ones(n,bool),mask.all(axis=1),secure,~strict[:,0]]):
        sizes[:,j]=np.bincount(group[take],minlength=g)
        v=average(field[take],strict[take]) if j==2 else main[take]
        np.add.at(values[:,j],group[take],v)
    # Store only block statistics, never individual patches or coordinate duplicates.
    i,l=np.nonzero(mask[:,1:])
    ref=gram(contrasts(field[i,1+l]),group[i],g)
    on=gram(contrasts(main[:,0]),group,g)
    paired=gram(contrasts(main[:,0]-main[:,1]),group,g)
    return dict(cell=key//32,band=(key%32)//2,stable=key%2,n=sizes,values=values,
                ref=ref,on=on,paired=paired)


def build(data):
    verify()
    idx,mask=selection(data)
    field,err=native(data,idx,mask)
    return dict(**summarize(data,idx,mask,field),error=err,slots=np.array(mask.sum()))


def check(t,n):
    if (t['n'][:,0].sum()!=n or (t['n'][:,0]<=0).any() or
        (t['n'][:,1:]>t['n'][:,:1]).any() or not np.isfinite(t['values']).all()):
        raise ValueError('equatorial summary')
    v=t['values'][:,0]
    for key,x in [('on',v[:,0]),('paired',v[:,0]-v[:,1])]:
        a=t[key]
        np.testing.assert_equal(a[:,0,0],t['n'][:,0])
        np.testing.assert_allclose(a[:,0,1:],contrasts(x).reshape(len(v),-1),atol=1.e-7,rtol=1.e-9)
    if (t['ref'][:,0,0].sum()+n!=t['slots'] or np.any(t['ref'][:,0,0]<2*t['n'][:,0])):
        raise ValueError('control slots')


def collect(read_only=True):
    data=b.collect('north')
    key=signature(Path(__file__),*[Path(z.__file__) for z in (s,a,b,bb,ranges,s.im,s.im.x,rs)],
             *data.values(),o.pr.DATA/'checksums.json',o.pr.DATA/'sources.json',
             ranges.MANIFEST,ranges.DATA/'ranges.json')
    if read_only and not PATH.exists():
        raise ValueError('run radio_blackbody_data')
    t=o.pr.cached(PATH,key,lambda:build(data))
    check(t,len(selection(data)[0]))
    return t


def run():
    t=collect(False)
    rows=[]
    for i,name in enumerate(a.BANDS):
        q=t['band']==i
        if q.any():
            counts=t['n'][q].sum(axis=0)
            rows.append(dict(band=name,regions=len(np.unique(t['cell'][q])),
                  **dict(zip(CUTS,counts,strict=True)),stable=t['n'][q&(t['stable']==1),0].sum(),
                  controls=t['ref'][q,0,0].sum()))
    write('flow',rows)
    write('precision',[dict(map=k,radius=r,error=t['error'][i,j]) for i,k in enumerate(['Y','T'])
               for j,r in enumerate(s.d.RADII[:2])])
    print('equator',PATH.stat().st_size,t['n'].sum(axis=0),t['slots'],flush=True)


if __name__=='__main__':
    run()
