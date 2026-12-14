"""Z89. Distinct-radio-source pair distances in common early and late pointings."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_increment_sample as b
from .compact import write_csv

u,s=b.u,b.s
EDGES=np.r_[s.EDGES['faint'][:-1],s.EDGES['main']]
TARGETS=['south','north','spt']
CASES=['main','fine','faint','bright','S','M','compact','interior','precise','within','strict']


@dataclass
class Layout:
    g: np.ndarray
    i: np.ndarray
    j: np.ndarray
    equal: np.ndarray
    weight: np.ndarray


@dataclass
class Cells:
    w: pd.DataFrame
    members: list
    ec: Layout
    cc: Layout
    field: np.ndarray
    tile: np.ndarray
    phase: np.ndarray
    mass: np.ndarray
    y: np.ndarray


def write(key,rows):
    write_csv(u.o.ROOT/'results'/('racs_dispersion_'+key+'.csv'),pd.DataFrame(rows))


def collect():
    v,z=u.a.collect()
    r=u.radio(v)
    w=b.microwave(v,z,r,b.radio(v,r))
    w['pk']=v['pk'][r.index]
    np.testing.assert_allclose(w.pk,w.lr+np.log(w.wide/w.p_wide),atol=1.e-12)
    np.testing.assert_allclose(w.lr,np.log(w.p_flux/w.flux),atol=1.e-12)
    return w


def select(w,target,case):
    if target not in TARGETS or case not in CASES:
        raise ValueError('analysis')
    if target=='spt':
        x=w[w.spt].copy()
        x['y']=x.sync
    else:
        x=w[w.act&((w.dec< -40.) if target=='south' else (w.dec>=-40.))].copy()
        x['y']=x.site
    filters=dict(faint=x.F<40.,bright=x.F>=40.,S=x.code==0,M=x.code==1,
           compact=(x.wide<1.07)&(x.p_wide<1.10),
           precise=(x.noise<.5)&(x.p_noise<.4)&(x.sep<=2.),
           interior=(x.radius<2.5)&(x.p_radius<2.5),
           strict=(x.flux>=25.)&(x.p_flux>=25.)&(x.F>=40.)&(x.near>150.)&(x.p_near>150.))
    return x[filters.get(case,x.F>0.)].reset_index(drop=True)


def circular(ra):
    mean=np.mean(np.exp(1j*np.deg2rad(ra)))
    if abs(mean)<.7:
        raise ValueError('unlocalized field')
    return np.rad2deg(np.angle(mean))%360.


def layout(members,which):
    parts=[]
    for k,(events,others) in enumerate(members):
        if which=='ec':
            i,j=np.repeat(events,len(others)),np.tile(others,len(events))
        else:
            group=others if which=='cc' else events
            a,b=np.triu_indices(len(group),k=1)
            i,j=group[a],group[b]
        if len(i)==0 or np.any(i==j):
            raise ValueError('self-pair or incomplete cell')
        parts.append(np.column_stack([np.full(len(i),k),i,j]))
    g,i,j=np.concatenate(parts).T
    equal=1./np.bincount(g)[g]
    mass=np.array([len(e) for e,c in members])
    weight=mass[g]*equal/mass.sum()
    np.testing.assert_allclose(np.bincount(g,weights=weight),mass/mass.sum())
    return Layout(g,i,j,equal,weight)


def build(w,case='main'):
    edges=EDGES
    if case=='fine':
        edges=np.sort(np.r_[edges,np.sqrt(edges[1:]*edges[:-1])])
    k=np.searchsorted(edges,w.F.values,side='right')-1
    if np.any((k<0)|(k>=len(edges)-1)):
        raise ValueError('flux outside cells')
    y=w.y.values
    if not np.isin(y,[0.,1.]).all():
        raise ValueError('binary event labels')
    y=y.astype(bool)
    field=w.p_field.values
    tile=w.tile.values
    a=np.column_stack([tile,field,w.code.values,k])
    _,bins=np.unique(a,axis=0,return_inverse=True)
    members=[]
    for j in np.unique(bins):
        i=np.flatnonzero(bins==j)
        e,c=i[y[i]],i[~y[i]]
        if len(e)>=(2 if case=='within' else 1) and len(c)>=2:
            members.append((e,c))
    if not members:
        raise ValueError('no usable cells')
    use=np.concatenate([np.r_[e,c] for e,c in members])
    if len(use)!=len(np.unique(use)):
        raise ValueError('cell reuse')
    mass=np.array([len(e) for e,c in members])
    first=[e[0] for e,c in members]
    ra=w.ra.values
    centers={f:circular(ra[field==f]) for f in np.unique(field[first])}
    phase=np.array([centers[f] for f in field[first]])
    return Cells(w,members,layout(members,'ec'),layout(members,'cc'),field[first],
               tile[first],phase,mass,y)


def datasets(w):
    for target in TARGETS:
        for case in CASES:
            a=select(w,target,case)
            z=build(a,case)
            yield z,dict(target=target,case=case)


def summary(z):
    cc=np.array([len(c) for e,c in z.members])
    n=int(z.mass.sum())
    return dict(rows=len(z.w),events=z.y.sum(),used=n,controls=cc.sum(),cells=len(z.mass),
              fields=len(np.unique(z.field)),tiles=len(np.unique(z.tile)),
              cross=len(z.ec.g),within_c=len(z.cc.g),retained=n/z.y.sum(),
              largest=z.mass.max()/n)


def blocks(z):
    yield 'field',0,0,z.field
    yield 'tile',0,0,z.tile
    for step in s.GRID:
        yield 'sky',*step,s.s.region(z.phase,*step)


def per_cell(p,value):
    if len(p.g)!=len(value):
        raise ValueError('pair length')
    return np.bincount(p.g,weights=p.equal*value)


def difference(p,x):
    return x[p.i]-x[p.j]


def jackknife(mass,y,group):
    if y.ndim!=2 or len(y)!=len(mass) or np.any(mass<=0.):
        raise ValueError('deletion layout')
    ids,ref=np.unique(group,return_inverse=True)
    if len(ids)<3:
        raise ValueError('too few occupied regions')
    weight=mass/mass.sum()
    point=weight@y
    part=np.zeros((len(ids),y.shape[1]))
    np.add.at(part,ref,weight[:,None]*y)
    share=np.bincount(ref,weights=weight)
    deleted=(point-part)/(1.-share[:,None])
    se=deleted.std(axis=0)*np.sqrt(len(ids)-1.)
    return point,se,deleted,ids,share


def inference(out,meta,z,values,primary='gap'):
    names=list(values)
    y=np.column_stack(list(values.values()))
    bag=[]
    if not np.isfinite(y).all():
        raise ValueError('finite statistics')
    for block,width,offset,group in blocks(z):
        if len(np.unique(group))<3:
            raise ValueError('insufficient regions')
        point,se,deleted,ids,share=jackknife(z.mass,y,group)
        k=len(ids)
        tcrit=t.isf(.0125,k-1)
        rec=dict(**meta,block=block,width=width,offset=offset,regions=k,share=share.max())
        for j,name in enumerate(names):
            row=dict(**rec,term=name,value=point[j],se=se[j],low=point[j]-tcrit*se[j],
                 high=point[j]+tcrit*se[j],min_delete=deleted[:,j].min(),max_delete=deleted[:,j].max())
            bag.append(row)
            if meta['case']=='main' or name==primary:
                out['grid'].append(row)
            if meta['case']=='main' and name==primary:
                out['delete'].extend(dict(**rec,region=i,weight=w,value=a)
                    for i,w,a in zip(ids,share,deleted[:,j],strict=True))
    for name in names:
        subset=[r for r in bag if r['term']==name]
        primary_test=int(name==primary and meta['target'] in ['south','north'] and meta['case']=='main')
        out['main'].append(dict(**meta,term=name,primary=primary_test,used=z.mass.sum(),
          value=subset[0]['value'],se=subset[0]['se'],max_se=max(r['se'] for r in subset),
          low=min(r['low'] for r in subset),high=max(r['high'] for r in subset),
          min_delete=min(r['min_delete'] for r in subset),max_delete=max(r['max_delete'] for r in subset),
          min_regions=min(r['regions'] for r in subset),share=max(r['share'] for r in subset)))
