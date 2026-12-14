"""Z58. Overlap-weighted comparisons at observed LRG positions."""
from dataclasses import dataclass
import numpy as np
import pandas as pd
from . import companion_mask_outcomes as u,registration_stats as rs

o=u.o
PRIMARY=['pixel','aperture','required','nvss']
SIGNS=99999
REPS=19999


def inputs():
    t,d=o.collect()
    q,s=o.selected(t,d)
    del t,d
    g=u.collect(q)
    u.check(g)
    return q,s,g


def contrast(x):
    return x[:,0].astype(float)-x[:,1:].mean(axis=1)


def outcomes(g,full=False):
    b=g['mask']
    y=dict(pixel=(b&3)!=0,aperture=(b&12)!=0,required=g['required']<=40000,nvss=g['nvss']<=20000)
    out={k:v[:,0] if k in ('pixel','aperture') else contrast(v) for k,v in y.items()}
    if full:
        y.update(S=(b&1)!=0,I=(b&2)!=0,both=(b&3)==3,
                 S37=(b&4)!=0,I37=(b&8)!=0,both37=(b&12)==12,
                 coincidence=y['required']&y['nvss'])
        for k,v in y.items():
            out[k+'_on']=v[:,0]
            out[k+'_off']=v[:,1:].mean(axis=1)
            out[k+'_diff']=contrast(v)
    return out


def pack(fields):
    """Encode integer columns injectively. Avoid hashing and guard int64 overflow."""
    key=np.zeros(len(fields[0]),dtype=np.int64)
    for v in fields:
        if not np.issubdtype(v.dtype,np.integer) and v.dtype!=bool:
            raise TypeError('matching fields must be integer')
        if v.shape!=key.shape:
            raise ValueError('key length')
        low=int(v.min())
        width=int(v.max())-low+1
        if (int(key.max())+1)*width>np.iinfo(np.int64).max:
            raise OverflowError('stratum key')
        key=key*width+(v.astype(np.int64)-low)
    return key


@dataclass
class Match:
    row: np.ndarray
    arm: np.ndarray
    weight: np.ndarray
    block: np.ndarray
    cells: np.ndarray
    mass: np.ndarray
    strata: int
    sizes: np.ndarray
    overlap: np.ndarray
    stratum: np.ndarray

    def totals(self,v):
        """Two sums per block. Each arm receives the same total weight per stratum."""
        return np.bincount(2*self.block+self.arm,weights=self.weight*v[self.row],
                           minlength=2*len(self.cells)).reshape(-1,2)

    def aggregate(self,y):
        return np.stack([self.totals(v) for v in y.values()],axis=-1)

    def info(self):
        return dict(strata=self.strata,blocks=len(self.cells),mass=self.mass.sum(),
                  near_n=(self.arm==0).sum(),projected_n=(self.arm==1).sum(),
                  near_eff=self.mass.sum()**2/np.square(self.weight[self.arm==0]).sum(),
                  projected_eff=self.mass.sum()**2/np.square(self.weight[self.arm==1]).sum())


def match(block,fields,near,projected,weights=None):
    """Harmonic overlap mass for each shared stratum within a sky block."""
    if np.any(near&projected) or near.dtype!=bool or projected.dtype!=bool:
        raise ValueError('arms')
    row=np.flatnonzero(near|projected)
    if not len(row):
        raise ValueError('no rows')
    key=pack([v[row] for v in [block,*fields]])
    code,j=np.unique(key,return_inverse=True)
    arm=projected[row].astype(int)
    idx=2*j+arm
    w=weights[row] if weights is not None else np.ones(len(row))
    if np.any(w<=0.) or not np.isfinite(w).all():
        raise ValueError('weight')
    sizes=np.bincount(idx,minlength=2*len(code)).reshape(-1,2)
    counts=np.bincount(idx,w,minlength=2*len(code)).reshape(-1,2)
    h=np.prod(counts,axis=1)/counts.sum(axis=1)
    k=h[j]>0.
    if not np.any(k):
        raise ValueError('no overlap')
    coeff=w[k]*h[j[k]]/counts.ravel()[idx[k]]
    cells,ib=np.unique(block[row[k]],return_inverse=True)
    mass=np.bincount(ib,weights=coeff*(arm[k]==0))
    np.testing.assert_allclose(mass,np.bincount(ib,weights=coeff*(arm[k]==1)),rtol=1.e-10)
    np.testing.assert_allclose(mass.sum(),h.sum(),rtol=1.e-10)
    return Match(row[k],arm[k],coeff,ib,cells,mass,(h>0.).sum(),sizes,h,j[k])


def design(q,s,width=6.,offset=0.,dz=20,depth='binary',angle=1,count=True,
           extra=(),survey=False,low=1500.,high=5000.,use=None,groups=None):
    block=rs.sky_blocks(q.ra.values,q.dec.values,width,offset)
    fields=[np.floor(dz*q.z.values).astype(int)]
    if count:
        fields.append(s['count'])
    if angle:
        fields.append(np.floor(angle*(s['angle']-4.)/1.5).astype(int))
    if depth=='binary':
        fields.extend([q.tile.values>=10,q.deep.values])
    elif depth in ('tile','kind'):
        fields.append(q[depth].values)
    elif depth!='none':
        raise KeyError(depth)
    fields.extend(extra)
    near,projected=(s['speed']<=low,s['speed']>=high) if groups is None else groups
    if use is not None:
        near,projected=near&use,projected&use
    return match(block,fields,near,projected,q.weight.values if survey else None)


def profile(h,y):
    totals=h.aggregate(y)
    diff=totals[:,0]-totals[:,1]
    mean,se,loo=rs.summarize(h.mass,diff)
    rate=totals.sum(axis=0)/h.mass.sum()
    rows=[]
    for j,key in enumerate(y):
        rows.append(dict(outcome=key,near=rate[0,j],projected=rate[1,j],delta=mean[j],
             se=se[j],lo_delete=loo[:,j].min(),hi_delete=loo[:,j].max()))
    return rows,totals


def tests(h,y):
    rows,totals=profile(h,y)
    delta=totals[:,0]-totals[:,1]
    p=rs.sign(delta/np.maximum(1.e-12,np.linalg.norm(delta,axis=0)),n=SIGNS)
    adjusted=rs.holm(p)
    percent=np.percentile(rs.bootstrap(h.mass,delta,n=REPS),[.5,2.5,50.,97.5,99.5],axis=0)
    out=[]
    for j,r in enumerate(rows):
        a,b,c,d,e=percent[:,j]
        out.append(dict(**h.info(),**r,reps=REPS,lo99=a,lo95=b,median=c,hi95=d,hi99=e,
                        signs=SIGNS,p=p[j],holm=adjusted[j]))
    blocks=[]
    for i,cell in enumerate(h.cells):
        r=dict(cell=cell,mass=h.mass[i])
        for k,label in enumerate(['near','projected']):
            r.update({label+'_'+name:totals[i,k,j] for j,name in enumerate(y)})
        blocks.append(r)
    return out,blocks

def balance(q,s,h,y):
    a,b=s['speed']<=1500.,s['speed']>=5000.
    fields=dict(z=q.z.values,dec=q.dec.values,north=q.north.values,
             photsys=q.tile.values>=10,ntile4=q.tile.values%10,deep=q.deep.values,
             observed90=q.kind.values>=20,weight=q.weight.values,count=s['count'],
             angle=s['angle'],far_angle=s['angle']>=5.5,
             companion_sep=s['companion_sep'],companion_weight=s['companion_weight'],
             companion_deep=s['companion_deep'],same_nearest=s['angular_id']==s['companion'],
             inner_total=s['inner'].sum(axis=1),
             **{'inner_'+str(k):v for k,v in enumerate(s['inner'].T)},
             **{'ring_'+str(k):v for k,v in enumerate(s['hist'].T)},**y)
    rows=[]
    for key,v in fields.items():
        v=v.astype(float)
        va,vb=v[a],v[b]
        av=np.array([va.mean(),vb.mean()])
        scale=np.sqrt((va.var()+vb.var())*.5)
        rate=h.totals(v).sum(axis=0)/h.mass.sum()
        if key in ('photsys','deep','count','far_angle'):
            np.testing.assert_allclose(rate[0],rate[1],atol=1.e-11)
        rows.append(dict(variable=key,near_n=len(va),projected_n=len(vb),
             near_raw=av[0],projected_raw=av[1],delta_raw=av[0]-av[1],scale=scale,
             near=rate[0],projected=rate[1],delta=rate[0]-rate[1],
             smd_raw=(av[0]-av[1])/scale if scale else 0.,
             smd=(rate[0]-rate[1])/scale if scale else 0.))
    return rows


def support(h):
    n=h.sizes
    rows=[]
    for value in [0,1,2,3,4,5,10,20,50]:
        bound=next((k for k in [1,2,3,4,5,10,20,50] if k>value),np.inf)
        k=(n.min(axis=1)>=value)&(n.min(axis=1)<bound)
        x=n[k]
        rows.append(dict(min_arm_ge=value,strata=len(x),near=x[:,0].sum(),
                    projected=x[:,1].sum(),mass=h.overlap[k].sum()))
    return rows


def run():
    q,s,g=inputs()
    h=design(q,s)
    y=outcomes(g,True)
    main={k:y[k] for k in PRIMARY}
    res,blocks=tests(h,main)
    terms=profile(h,y)[0]
    o.write('test',res)
    o.write('blocks',blocks)
    o.write('terms',terms)
    o.write('support',support(h))
    o.write('balance',balance(q,s,h,main))
    print(pd.DataFrame(res).to_string(index=False))


if __name__=='__main__':
    run()
