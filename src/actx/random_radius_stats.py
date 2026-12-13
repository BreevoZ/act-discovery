"""Z30. Aggregate random-center associations and compare identical area weights."""
import numpy as np
import pandas as pd
from . import random_radius as p,moving_stats as s
from .inference import group_sum,holm
from .compact import write_csv

a,al=s.a,s.al
FILES=['support','counts','matrix','tests']
REAL='galaxy'
PRIMARY='joint'
CASES=[REAL]+p.CASES


def combine(pilot,complement):
    np.testing.assert_array_equal(pilot['block'],complement['block'])
    z={name:pilot[name]+complement[name] for name in pilot if name!='block'}
    z['block']=pilot['block']
    z['audit'][:,1:3]=np.maximum(pilot['audit'][:,1:3],complement['audit'][:,1:3])
    return z


def inventory(label,z,parent):
    for j,name in enumerate(p.CASES):
        w=z['norm'][:,j]
        n=z['size'][:,j]
        count=n.sum()
        if count<=0. or len(w[w>0.])<2:
            raise ValueError(('insufficient areas',label,name))
        rms=np.sqrt(z['power'][:,j].sum(axis=0)/w.sum())
        v=z['means'][:,j].sum(axis=0)/w.sum()
        total=z['total'][:,j].sum(axis=0)/w.sum()
        # Both means are arithmetic over bands and measurement radii, as diagnostics.
        yield 'support',dict(sample=label,selection=name,centers=z['initial'].sum(),
            optical=z['neighbors'].sum(),eligible=z['eligible'][:,j].sum(),n=count,
            groups=(n>0).sum(),real_n=parent['n'][n>0,0].sum(),norm=w.sum(),
            effective=w.sum()**2/z['norm2'][:,j].sum(),peak=w.max()/w.sum(),
            core=z['core'][:,j,0].sum(),any_z_core=z['core'][:,j,1].sum(),
            near=z['donor'][:,j,0].sum(),donor_core=z['donor'][:,j,1].sum(),
            z=v[0],count8=v[1],count12=v[2],count16=v[3],mean_core=v[4],mean_weight=v[5],
            rms8=rms[0],rms12=rms[1],rms16=rms[2],fraction=total[:,:,p.FIELDS.index('usable')].mean(),
            pairs=total[:,:,p.FIELDS.index('matched')].mean(),audit=int(z['audit'][:,0].sum()),
            check_optical=z['audit'][:,1].max(),check_sky=z['audit'][:,2].max())
        for k,field in enumerate(['z','N8','N12','N16']):
            edges=p.BOUNDARY if k==0 else p.COUNT
            hist=z['redshift'][:,j].sum(axis=0) if k==0 else z['hist'][:,j,k-1].sum(axis=0)
            np.testing.assert_equal(hist.sum(),count)
            for lo,hi,tot in zip(edges[:-1],edges[1:],hist):
                yield 'counts',dict(sample=label,selection=name,field=field,low=lo,high=hi,
                    count=tot,n=count,fraction=tot/count)


def compare(one,other):
    """Hold harmonic weights fixed. Both numerator and denominators are per area."""
    n,a=one
    m,b=other
    good=(n>0.)&(m>0.)
    x=np.zeros_like(n,dtype=float)
    x[good]=n[good]*m[good]/(n[good]+m[good])
    raw=np.zeros_like(a,dtype=float)
    shape=(-1,)+(1,)*(a.ndim-1)
    raw[good]=x[good].reshape(shape)*(a[good]/n[good].reshape(shape)-b[good]/m[good].reshape(shape))
    return x,raw


def families(label,z,parent,pilot=None,complement=None):
    base=p.k.from_parent(parent)
    real=base['n'],base['matrix']
    yield REAL,real
    for j,key in enumerate(p.CASES):
        yield key,(z['norm'][:,j],z['matrix'][:,j])
    yield 'galaxy_minus_random',compare(real,(z['norm'][:,0],z['matrix'][:,0]))
    if label=='full':
        yield 'pilot_minus_complement',compare((pilot['norm'][:,0],pilot['matrix'][:,0]),
                                               (complement['norm'][:,0],complement['matrix'][:,0]))


def results(label,z,parent,pilot=None,complement=None):
    yield from inventory(label,z,parent)
    for name,(w,total) in families(label,z,parent,pilot,complement):
        sel=w>0.
        block=z['block'][sel]
        n=w[sel]
        est,u,leave=al.matrices(total[sel],n)
        for i,filt in enumerate(p.FILTERS):
            for j,field in enumerate(p.FIELDS):
                meta=dict(sample=label,selection=name,filter=filt,field=field,norm=n.sum())
                val=est[i,j]
                dev=u[:,i,j]
                drop=leave[:,i,j]
                err=s.grouped(dev)
                for v,other in np.ndindex((3,3)):
                    yield 'matrix',dict(**meta,groups=len(block),optical=al.RADII[v],measured=al.RADII[other],
                             value=val[v,other],se=err[v,other])
                for width,offset in a.GEO:
                    groups=a.merge_blocks(block,width,offset)
                    q=group_sum(dev,groups)
                    info=dict(**meta,width=width,offset=offset,groups=len(q))
                    yield 'tests',dict(**info,test='trace',**s.measure(val,q,drop,'trace'))
                    if name in [REAL,PRIMARY] and field in s.Y+['matched']:
                        yield 'tests',dict(**info,test='all',**s.full(val,q,drop,width==6))


def adjust(t):
    y=t.field.isin(s.Y)
    test=t.test.eq('trace')
    primary=t.selection.eq(PRIMARY)
    for label,mask,prob,count in [
       ('maps',primary&y,'one',8),
       ('matched',primary&t.field.eq('matched'),'one',4),
       ('controls',primary&t.field.isin(s.NULL)&test,'two',6),
       ('core',t.selection.isin(['core0','empty3'])&y&test,'one',8),
       ('difference',t.selection.eq('galaxy_minus_random')&y&test,'two',4)]:
        groups=t[mask].groupby(['sample','width','offset'])
        if (groups.size()!=count).any() or len(groups)!=t['sample'].nunique()*len(a.GEO):
            raise ValueError('test family')
        t.loc[mask,'family']=label
        t.loc[mask,'adjusted']=groups[prob].transform(holm)


def check_galaxy(t):
    ref=pd.read_csv(p.c.OUT/'moving_alignment.csv')
    q=ref[(ref.survey=='lrg')&ref.model.eq('joint')&ref.field.isin(p.FIELDS)&
          (ref.width==6)&ref.test.eq('trace')]
    x=t[t.selection.eq(REAL)&(t.width==6)&t.test.eq('trace')]
    z=x.merge(q,on=['filter','field'],validate='many_to_one')
    if len(z)!=len(x):
        raise ArithmeticError('missing reference')
    for field in ['value','se','low','high']:
        np.testing.assert_allclose(z[field+'_x'],z[field+'_y'],atol=1.e-10)


def run(version):
    if version not in ['pilot','replication']:
        raise ValueError('measurement phase')
    pilot,parent=p.collect('pilot',read_only=True)
    if version=='pilot':
        sets=[('pilot',pilot,())]
    else:
        comp,_=p.collect('complement',read_only=True)
        sets=[('complement',comp,()),('full',combine(pilot,comp),(pilot,comp))]
    out={k:[] for k in FILES}
    for label,z,args in sets:
        for name,row in results(label,z,parent,*args):
            out[name].append(row)
    data={name:pd.DataFrame(part) for name,part in out.items()}
    t=data['tests']
    adjust(t)
    check_galaxy(t)
    sel=t.family.eq('maps')&(t.width==6)
    print(data['support'][['sample','selection','n','groups','core','any_z_core','near']].to_string(index=False))
    print(t[sel][['sample','filter','field','test','value','se','adjusted']].to_string(index=False))
    for name,v in data.items():
        write_csv(p.c.OUT/f'random_radius_{version}_{name}.csv',v)


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('version',choices=['pilot','replication'])
    run(parser.parse_args().version)
