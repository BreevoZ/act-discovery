"""Cluster projections, exact partition and reselected conditional fits for Z11c."""
import json
from pathlib import Path
from dataclasses import dataclass
import numpy as np
from astropy.coordinates import SkyCoord
from scipy.spatial import cKDTree
from . import field_positions as fp, coherence_stats as s, catalog
from .compact import signature,write_npz
from .fetch import raw,sha,DATA
from .geometry import ARCMIN

BASE=fp.BASE/'partition'
c,cm,cd=fp.c,fp.cm,fp.cd
COLUMNS=cd.fields('gas')
MAIN='y4_10'
NOPT=len(c.LEVELS['full'])+1
SUMMARY=['slope','residual_rms','one_rms','partial_r','remaining']
TERMS=['contribution','raw','leverage','fraction']


@dataclass
class Catalogs:
    xy: np.ndarray
    z: np.ndarray
    snr: np.ndarray
    gas: np.ndarray

    @classmethod
    def read(cls):
        manifest=json.loads((DATA/'checksums.json').read_text())
        for key in ['act','xray']:
            if sha(raw(key))!=manifest[key]['sha256']:
                raise ValueError('cluster catalog checksum')
        with catalog.table('act') as act:
            x=c.points(act['RADeg'],act['decDeg'])
            z=act['redshift'].astype(float)
            snr=act['fixed_SNR'].astype(float)
        with catalog.table('xray') as er:
            t=c.points(er['RA_XFIT'],er['DEC_XFIT'])
        if len(t)!=12247 or len(x)!=10040 or not np.isfinite(z+snr).all():
            raise ValueError('catalog integrity')
        return cls(x,z,snr,t)

    def masks(self,a,lo,hi):
        p=c.points(a.ra.values,a.dec.values)
        def arc(r):
            v=cKDTree(r).query(p,workers=4)[0]
            return 2*np.arcsin(v*.5)/ARCMIN
        sky=SkyCoord(a.ra.values,a.dec.values,unit='deg').galactic
        j=(self.z>lo-.02)&(self.z<hi+.02)
        return dict(distance=arc(self.xy),linked=arc(self.xy[j])<=20.,
                    high=arc(self.xy[self.snr>=8.])<=20.,xray=arc(self.gas)<=20.,
                    west=(sky.l.deg>180.)&(np.abs(sky.b.deg)>20.))


def markers(m,s,k):
    r=m['distance']
    tag={'inside':r<=10.,'annulus':(r>10.)&(r<=20.),'beyond':r>20.,
         'near':r<=20.,'same_interval':m['linked'],
         'out_of_interval':(r<=20.)&~m['linked'],'snr8':m['high']}
    for h in (1,2,4):
        tag['tail'+str(h)]=np.abs(k)>h
    for h in (2,4):
        tag['companions'+str(h)]=s>=h
    if np.any((tag['snr8']|tag['same_interval'])&tag['beyond']):
        raise ValueError('nested cluster neighborhoods')
    return tag


def scatter(block,n,u,keep):
    """Within-area intercept removal, with fresh means under each case selection."""
    labels=np.unique(block)
    edges=np.r_[0,1+np.flatnonzero(np.diff(block)),len(block)]
    if len(labels)!=len(edges)-1 or np.any(np.diff(block)<0) or not np.isfinite(u).all():
        raise ValueError('ordered, finite observations required')
    r=np.zeros_like(u)
    size=np.zeros(len(labels),int)
    for j,(l,h) in enumerate(zip(edges[:-1],edges[1:])):
        w=keep[l:h]
        if w.any():
            r[l:h][w]=c.absorb(n[l:h][w],u[l:h][w])[0]
            size[j]=w.sum()
    return labels,size,edges,r


def group_products(r,edges):
    return np.array([r[l:h].T@r[l:h] for l,h in zip(edges[:-1],edges[1:])])


def feature_fit(block,n,w,keep):
    b,size,edges,t=scatter(block,n,w,keep)
    x=group_products(t,edges)
    ok=size>0
    if ok.sum()<4:
        raise ValueError('too few regions')
    return s.View(b[ok],size[ok].astype(float),x[ok])


def components(g,a,counts,number):
    # g = (W,S,K) scatter after intercept removal. a adds an uncentered K column.
    u=s.residuals(g)
    den=(u.swapaxes(-1,-2)@g@u)[...,0,0]
    v=u[...,None,:,:]
    f=v.swapaxes(-1,-2)@a[...,:-1,:]
    t=f[...,:-1]@v
    return np.stack([t[...,0,1]/den[...,None],f[...,0,-1]/den[...,None],
                     t[...,0,0]/den[...,None],counts/number[...,None]],axis=-1)


def contributions(block,n,u,tags):
    b,size,edges,t=scatter(block,n,u,np.ones(len(n),bool))
    g=group_products(t,edges)
    z=np.c_[t,u[:,-1]]
    values=np.column_stack(list(tags.values()))
    count=np.add.reduceat(values.astype(float),edges[:-1],axis=0)
    a=np.empty((len(b),len(tags),z.shape[1],z.shape[1]))
    for i,(l,h) in enumerate(zip(edges[:-1],edges[1:])):
        r=z[l:h]
        for j in range(len(tags)):
            v=r[values[l:h,j]]
            a[i,j]=v.T@v
    data=g,a,count,size
    sums=tuple(v.sum(axis=0) for v in data)
    base=components(*sums)
    score=components(*(h+1j*1.e-20*x for h,x in zip(sums,data))).imag/1.e-20
    deleted=components(*(h-x for h,x in zip(sums,data)))
    if not np.isfinite(deleted).all():
        raise ValueError('missing leave-one component')
    np.testing.assert_allclose(score.sum(axis=0),0.,atol=2.e-9)
    mask=np.ones(len(b),bool)
    return {name:cm.Estimate(b,mask,mask,TERMS,base[j],score[:,j],deleted[:,j])
            for j,name in enumerate(tags)}


def validate(parts,fit):
    for key in ('value','score','deleted'):
        total=getattr(fit,key)[...,0]
        for terms in [('inside','annulus','beyond'),('near','beyond'),
                      ('same_interval','out_of_interval','beyond')]:
            value=sum(getattr(parts[k],key) for k in terms)
            for col in range(2):
                np.testing.assert_allclose(value[...,col],total,atol=5.e-10)
            np.testing.assert_allclose(value[...,2:],0. if key=='score' else 1.,atol=5.e-10)


def estimate_all(block,n,x,y,strict,m):
    keep=np.ones(len(n),bool)
    within=m['distance']<=20.
    clean=~within
    aperture=y[:,COLUMNS.index(MAIN)]
    allcases={'all':keep,'outside10':m['distance']>10.,'outside20':clean,
              'outside30':m['distance']>30.,'outside_snr8':~m['high'],
              'strict':strict,'strict20':strict&clean,
              'west':m['west'],'west_xray':m['west']&~m['xray'],
              'west_both':m['west']&~m['xray']&clean}
    for j in [1,2,4]:
        allcases['clip'+str(j)]=keep
    u=np.c_[x[:,:NOPT],aperture]
    estimates={}
    def fit(label,selector,k):
        v=feature_fit(block,n,np.c_[x[:,:NOPT],k],selector)
        val=s.estimate(v)
        estimates[label]=(val,int(v.n.sum()))
    for label,selector in allcases.items():
        k=aperture
        if label.startswith('clip'):
            cut=int(label[-1])
            k=np.clip(k,-cut,cut)
        fit(label,selector,k)
    for field in ['cib4_10','triple_10','tsznull_10']:
        fit(field,keep,y[:,COLUMNS.index(field)])
        fit(field+'_outside20',clean,y[:,COLUMNS.index(field)])
    parts=contributions(block,n,u,markers(m,u[:,-2],aperture))
    validate(parts,estimates['all'][0])
    return estimates,parts


def encode(results):
    arrays={}
    for prefix,group in [('refit',results[0]),('part',results[1])]:
        for label,record in group.items():
            k=prefix+'__'+label+'__'
            if prefix=='refit':
                e,n=record
                arrays[k+'n']=np.asarray(n)
            else:
                e=record
            for name in ['block','value','score','deleted']:
                arrays[k+name]=getattr(e,name)
    return arrays


def decode(arrays):
    out={'refit':{},'part':{}}
    for name,block in arrays.items():
        kind,label,f=name.split('__')
        if f!='block':
            continue
        m=np.ones(len(block),bool)
        v,h,d=[arrays[kind+'__'+label+'__'+k] for k in ('value','score','deleted')]
        cols=SUMMARY if kind=='refit' else TERMS
        if (v.shape!=(len(cols),) or h.shape!=d.shape or h.shape!=(len(block),len(cols)) or
            not np.isfinite(h+d).all() or not np.isfinite(v).all() or not np.all(np.diff(block)>0)):
            raise ValueError('invalid regional product')
        e=cm.Estimate(block,m,m,cols,v,h,d)
        out[kind][label]=(e,int(arrays['refit__'+label+'__n'])) if kind=='refit' else e
    validate(out['part'],out['refit']['all'][0])
    return out['refit'],out['part']


def compare(tag,refits,items):
    for name,mask in [('all','gas'),('strict','clear')]:
        t=fp.table(items,tag,mask)
        v=s.select(t,mask,MAIN)
        old=s.estimate(v)
        e,n=refits[name]
        if n!=v.n.sum():
            raise ValueError('n')
        for attr in ['block','value','score','deleted']:
            np.testing.assert_allclose(getattr(e,attr),getattr(old,attr),atol=2.e-9)


def run():
    items=fp.originals()
    tags=fp.TAGS
    base=signature(Path(__file__),Path(catalog.__file__),Path(s.__file__),fp.dependency())
    keys={k:signature(base,k,*fp.table(items,k).values(),*fp.table(items,k,'clear').values()) for k in tags}
    paths={k:BASE/(k+'.npz') for k in tags}
    needed=[k for k in tags if not paths[k].exists()]
    if needed:
        cat=Catalogs.read()
        for tag,a,n,x,y in fp.observe(needed,items):
            m=cat.masks(a,*fp.LIMITS[fp.tag_parts(tag)[0]])
            results=estimate_all(a.block.values,n,x,y,a.strict.values,m)
            compare(tag,results[0],items)
            arrays=encode(results)
            decode(arrays)
            write_npz(paths[tag],ident=keys[tag],digest=signature(*arrays.values()),**arrays)
            print('stored',tag,len(arrays),flush=True)
    data={}
    for tag in tags:
        with np.load(paths[tag],allow_pickle=False) as z:
            arrays={k:z[k] for k in z.files if k not in ['ident','digest']}
            if str(z['ident'])!=keys[tag] or str(z['digest'])!=signature(*arrays.values()):
                raise ValueError('changed partition checkpoint')
        data[tag]=decode(arrays)
        compare(tag,data[tag][0],items)
    return data


if __name__=='__main__':
    run()
