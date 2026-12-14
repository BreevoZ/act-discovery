"""Z106. Within-origin and separation contrasts across Gaussian tile labels."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_tile_sample as d,racs_mid_sample as s

CHECKS=['alignment','handed','ellipticity','axis_strength','sep','cos2_bearing','sin2_bearing',
        'log_flux','shape','elongation','log_noise','tile_radius','latitude','neighbor_radial']
DESIGNS=['main','narrow','broad','bearing','bearing2','shape','noise','flux','radius',
         'close','far','joint','strength','compact','stretched']


@dataclass
class Design:
    """Support can only shrink in a deletion. Trim edges outside shared cells once."""
    first: np.ndarray
    second: np.ndarray
    cell: np.ndarray
    same: np.ndarray
    origin: np.ndarray
    size: int

    def weights(self,keep=None):
        k=(keep[self.first]&keep[self.second]) if keep is not None else np.ones(len(self.first),bool)
        idx=self.cell*2+self.same
        count=np.bincount(idx[k],minlength=len(self.origin)*2)
        ok=(count[::2]>0)&(count[1::2]>0)
        support=np.bincount(self.origin[ok],minlength=self.size)
        n=(support>0).sum()
        if n<1:
            raise ValueError('empty deletion')
        weight=np.zeros(len(self.first))
        use=k&ok[self.cell]
        weight[use]=1./(n*support[self.first[use]]*count[idx[use]])
        weight[~self.same]*=-1.
        return weight,n,ok.sum()


def build(i,j,same,bins,size):
    """Keep only origin and bin combinations represented by both kinds of neighbor."""
    i,j,same=np.asarray(i),np.asarray(j),np.asarray(same,dtype=bool)
    # A lexicographic factorization avoids any assumption on the range of the bin codes.
    order=np.lexsort((*bins,i))
    change=i[order[1:]]!=i[order[:-1]]
    for z in bins:
        change|=z[order[1:]]!=z[order[:-1]]
    key=np.empty(len(i),dtype=np.int64)
    key[order]=np.cumsum(np.r_[False,change])
    n=np.bincount(key)
    exposed=np.bincount(key,weights=same.astype(float))
    ok=(exposed>0)&(exposed<n)
    keep=ok[key]
    origin=i[order[np.r_[True,change]]][ok]
    code=(np.cumsum(ok)-1)[key[keep]]
    return Design(i[keep],j[keep],code,same[keep],origin,size),keep


def arrange(w,p,case='main',labels=None):
    if case not in DESIGNS:
        raise ValueError('unknown design')
    wbin={'narrow':.05,'broad':.2}.get(case,.1)
    lo,hi={'close':(.2,.7),'far':(.7,1.2)}.get(case,(.2,1.2))
    sep=np.round(p.sep,11)
    ok=(sep>=lo)&(sep<hi)
    i,j=p.i,p.j
    if case in ['compact','stretched']:
        short=w.elong.values<.05
        ok&=(short[i]&short[j]) if case=='compact' else (~short[i]&~short[j])
    labels=w.tile.values if labels is None else labels
    flag=labels[i]==labels[j]
    # Restore ties on bin edges lost to spherical floating-point roundoff.
    keys=[np.floor(np.round((p.sep-.2)/wbin,9))]
    if case in ['bearing','bearing2','joint']:
        num=2 if case=='bearing2' else 4
        keys.append(np.floor(np.mod(p.alpha,np.pi)*num/np.pi))
    if case=='shape':
        keys.append(np.floor((w.ratio.values[j]-1.)/.05))
    if case in ['noise','joint']:
        keys.append(np.floor(np.log(w.noise.values[j]/.25)/.2))
    if case=='flux':
        keys.append(np.floor(np.log(w.flux.values[j]/10.)/.2))
    if case=='radius':
        keys.append(np.floor(w.radius.values[j]))
    if case=='strength':
        keys.append(np.floor(w.elong.values[j]/.05))
    design,g=build(i[ok],j[ok],flag[ok],[v[ok] for v in keys],len(w))
    return design,p.subset(np.flatnonzero(ok)[g])


def measurement(w,p):
    unit=np.exp(2.j*np.deg2rad(w.pa.values))
    y=p.relative(unit)
    i,j=p.i,p.j
    factor=w.ell.values[i]*w.ell.values[j]
    obj=w.iloc[j]
    radial=(unit[j]*np.exp(-2.j*p.beta)).real
    x=np.column_stack([y.real,y.imag,y.real*factor,factor,p.sep,np.cos(2.*p.alpha),np.sin(2.*p.alpha),
                       np.log(obj.flux),obj.ratio,obj.elong,np.log(obj.noise),obj.radius,obj.lat,radial])
    if not np.isfinite(x).all() or x.shape[1]!=len(CHECKS):
        raise ArithmeticError('pair features')
    return x


def blocks(w):
    for width,phase in s.s.GRID:
        yield 'sky',width,phase,s.s.s.region(w.ra.values,width,phase)
    yield 'tile',0,0,w.tile.values


def supported(w,design,weight,meta,n,ncell):
    plus=weight.clip(min=0.)
    minus=(-weight).clip(min=0.)
    rows=[]
    for same,v in enumerate([minus,plus]):
        origin=np.bincount(design.first,v,minlength=len(w))
        links=np.bincount(design.second,v,minlength=len(w))
        if (v>0.).sum()==0 or (origin>0.).sum()!=n:
            raise ArithmeticError('support')
        np.testing.assert_allclose(origin[origin>0.],1./n,rtol=1.e-9)
        np.testing.assert_allclose(v.sum(),1.)
        rows.append(dict(**meta,same=same,origins=n,cells=ncell,pairs=(v>0.).sum(),
                         neighbors=(links>0.).sum(),effective=1./(links@links),
                         max_weight=links.max(),tiles=np.unique(w.tile.values[origin>0.]).size))
    zero=np.bincount(design.cell,weight)
    np.testing.assert_allclose(zero,0.,atol=1.e-10)
    return rows


def analyze(out,w,p,sample='main',case='main'):
    obj,q=arrange(w,p,case)
    x=measurement(w,q)
    weight,n,ncell=obj.weights()
    point=weight@x
    same=weight.clip(min=0.)@x
    different=(-weight).clip(min=0.)@x
    np.testing.assert_allclose(same-different,point,atol=1.e-10)
    meta=dict(sample=sample,case=case,total=len(w),origins=n,cells=ncell,edges=len(q.i))
    out['support'].extend(supported(w,obj,weight,dict(sample=sample,case=case),n,ncell))
    main=sample==case=='main'
    take=len(CHECKS) if main else 4
    if take<len(CHECKS):
        x=np.ascontiguousarray(x[:,:take])
    spatial=[]
    tile=None
    for kind,width,phase,region in blocks(w):
        ids=np.unique(np.r_[region[q.i],region[q.j]])
        if len(ids)<3:
            raise ValueError('sky support')
        trial=[]
        for reg in ids:
            wt,m,cells=obj.weights(region!=reg)
            trial.append(wt@x)
            if main:
                out['delete'].append(dict(kind=kind,width=width,phase=phase,region=reg,origins=m,
                       cells=cells,edges=np.count_nonzero(wt),alignment=trial[-1][0],handed=trial[-1][1]))
        obs=np.stack(trial)
        se=obs.std(axis=0)*np.sqrt(len(obs)-1)
        half=t.isf(.025,len(obs)-1)*se
        run=np.stack([se,half,obs.min(axis=0),obs.max(axis=0)])
        if kind=='tile':
            tile=run
        else:
            spatial.append(run)
        if main:
            out['grid'].extend(dict(**meta,kind=kind,width=width,phase=phase,regions=len(ids),
                   term=key,value=point[j],se=se[j],low=point[j]-half[j],high=point[j]+half[j],
                   min_delete=run[2,j],max_delete=run[3,j]) for j,key in enumerate(CHECKS))
    grids=np.stack(spatial)
    for j,key in enumerate(CHECKS[:take]):
        value=point[j]
        sky=grids[:,1,j].max()
        out['main'].append(dict(**meta,term=key,primary=int(main and j==0),
           same=same[j],different=different[j],value=value,se=grids[0,0,j],max_se=grids[:,0,j].max(),
           sky_low=value-sky,sky_high=value+sky,tile_se=tile[0,j],tile_low=value-tile[1,j],
           tile_high=value+tile[1,j],low=value-max(sky,tile[1,j]),high=value+max(sky,tile[1,j]),
           min_delete=min(grids[:,2,j].min(),tile[2,j]),max_delete=max(grids[:,3,j].max(),tile[3,j])))


def run():
    z=d.population()
    out={k:[] for k in ['main','support','grid','delete']}
    for sample in d.SETS:
        w=d.select(z,sample)
        p=d.pairs(w).directed()
        for case in DESIGNS if sample=='main' else ['main']:
            analyze(out,w,p,sample,case)
            if sample==case=='main':
                print(out['main'][0],flush=True)
        print(sample,len(w),len(p.i),flush=True)
    for k,rows in out.items():
        d.write('axes_'+k,rows)


if __name__=='__main__':
    run()
