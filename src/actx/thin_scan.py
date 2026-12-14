"""Z35b. Paired effects, simultaneous intervals and extrema for monotone radial profiles."""
import numpy as np
from scipy.stats import t as student
from . import thin_support as b
from .inference import group_sum

t,a=b.t,b.a
S=a.s
N=b.M
PRIMARY=b.PRODUCTS
DRAWS=39999
SEED=203869
FLOOR=.001
TABLES=['tracks','limits','outer','parts','cases','paired','simultaneous','bounds','examples']


def track(steps,pieces):
    labels=b.keys()
    for rec in steps:
        info=rec['check']
        r=rec['radius']
        c=rec['res']
        values={name:q.value[0] for name,q in c.items()}
        errors={name:S.se(q.score[:,0]) for name,q in c.items()}
        yield 'limits',dict(radius=r,equality_error=info['error'],
                  limit_error=info['limit_error'],norm_ratio=info['relative'][0])
        for i,meta in enumerate(labels):
            row=dict(**meta,radius=r,limit=info['limit'][0,i])
            for name in values:
                row[name]=values[name][i]
                row[name+'_se']=errors[name][i]
            yield 'tracks',row
        if rec['alt'] is not None:
            alt=rec['alt']
            for i,name in enumerate(t.m.CASES):
                for k,field in enumerate(a.NAMES):
                    row=dict(case=name,field=field,radius=r)
                    for term in ['change','refit','reuse','prediction','retained']:
                        row[term]=alt[term].value[i,k]
                        row[term+'_se']=S.se(alt[term].score[:,i,k])
                    yield 'cases',row
    for j,m in enumerate(labels):
        x,y=pieces
        def get(x,label):
            return x[label][0,j]
        raw=get(y,'raw')-get(x,'raw')
        inner=get(y,'inner')-get(x,'inner')
        yield 'outer',dict(**m,initial_raw=get(x,'raw'),initial_inner=get(x,'inner'),
            retained_raw=get(y,'raw'),retained_inner=get(y,'inner'),raw=raw,inner=inner,change=raw+inner)
        if m['kind']=='step':
            continue
        for h,index in enumerate(x['columns']):
            z,q=divmod(index,N)
            start=x['part'][0,h,j]
            end=y['part'][0,h,j]
            yield 'parts',dict(field=m['field'],z0=b.f.ZS[z],z1=b.f.ZS[z+1],
                        r0=b.R[q-1],r1=b.R[q],initial=start,retained=end,change=end-start)


def simultaneous(value,score,seed=SEED,draws=DRAWS):
    """One multiplier per geographic group shared across all outputs."""
    n=len(score)
    scale=S.se(score)
    if scale.min()<=0. or abs(score.sum(axis=0)).max()>1.e-8:
        raise ValueError('degenerate or noncentered score')
    unit=score/scale*np.sqrt(n/(n-1.))
    np.testing.assert_allclose((unit**2).sum(axis=0),1.,atol=1.e-11)
    rng=np.random.default_rng(seed)
    maxima=[]
    for j in range(0,draws,2048):
        weights=rng.standard_normal((min(2048,draws-j),n))
        maxima.append(abs(weights@unit).max(axis=1))
    maximum=np.concatenate(maxima)
    cutoff=np.quantile(maximum,.95,method='higher')
    stat=value/scale
    pad=student.ppf(1.-.025/len(value),n-1)
    for j,v in enumerate(stat):
        yield dict(groups=n,family=len(value),draws=draws,seed=seed,value=value[j],
               se=scale[j],stat=v,individual=2.*student.sf(abs(v),n-1),cutoff=cutoff,
               maxp=(1+(maximum>=abs(v)).sum())/(1+len(maximum)),
               lower=value[j]-cutoff*scale[j],upper=value[j]+cutoff*scale[j],
               bonf=pad,bonf_low=value[j]-pad*scale[j],bonf_high=value[j]+pad*scale[j])


def uncertainties(steps,blocks):
    labels=b.keys()
    def table(indices):
        records=[]
        level=[]
        influence=[]
        for row in steps:
            r=row['radius']
            result=row['res']['change']
            for j in indices:
                if labels[j]['kind']=='step' and labels[j]['edge']>r:
                    continue
                records.append(dict(radius=r,**labels[j]))
                level.append(result.value[0,j])
                influence.append(result.score[:,0,j])
        return records,np.array(level),np.array(influence).T
    core=b.F
    families=dict(maps=PRIMARY,controls=[core],generators=[
           j for j,q in enumerate(labels) if q['kind']=='step'])
    x=steps[-1]['res']['change']
    y=steps[b.PIVOT-1]['res']['change']
    for i,(width,off) in enumerate(S.geo.GEO):
        group=S.geo.merge_blocks(blocks,width,off)
        for name,i0 in families.items():
            if width!=6. and name=='generators':
                continue
            meta,v,s=table(i0)
            q=group_sum(s,group)
            for attrs,item in zip(meta,simultaneous(v,q,SEED+i),strict=True):
                yield 'simultaneous',dict(sequence=name,**attrs,width=width,offset=off,**item)
        for role,u in [('short',y),('full',x),('difference',x-y)]:
            z=group_sum(u.score[:,0],group)
            err=S.se(z)
            for j,meta in enumerate(labels):
                if meta['kind']=='step':
                    continue
                value=u.value[0,j]
                yield 'paired',dict(**meta,term=role,width=width,offset=off,
                    groups=len(z),value=value,se=err[j],stat=value/err[j],peak=abs(z[:,j]).max())


def vertices(o,h,floor):
    """Vertices of a simplex after one linear lower bound on its denominator."""
    if floor<0. or o.shape!=h.shape or o.ndim!=1 or not np.isfinite(o+h).all():
        raise ValueError('signals and bound')
    keep=np.flatnonzero(o>=floor)
    fail=np.flatnonzero(o<floor)
    for i in keep:
        yield int(i),int(i),1.,o[i],h[i]
        if o[i]==floor:
            continue
        for j in fail:
            w=(floor-o[j])/(o[i]-o[j])
            yield int(i),int(j),w,floor,w*h[i]+(1.-w)*h[j]


def bounds(steps):
    labels=b.keys()
    for row in steps:
        r=row['radius']
        signal=row['res']['observed'].value[0]
        residual=row['res']['residual'].value[0]
        for name in ['common','separate']:
            selected=[j for j,t in enumerate(labels) if t['kind']=='step' and t['edge']<=r and
                        (t['bin']==-1)==(name=='common')]
            o,h=signal[selected],residual[selected]
            maxo=o.max()
            zero=[v[4] for v in vertices(o,h,0.) if v[3]==0.]
            # Use the 1 ppb requirement where feasible. Report the actual floor in every row.
            floor=min(FLOOR,.5*maxo) if maxo>0. else 0.
            constrained=list(vertices(o,h,floor)) if floor>0. else []
            base=dict(radius=r,span=name,rays=len(o),floor=floor,positive=int(maxo>0.))
            if not constrained:
                yield 'bounds',dict(**base,min_o=o.min(),max_o=maxo,min_residual=h.min(),
                    max_residual=h.max(),pos_lower_unbounded=0,pos_upper_unbounded=0,
                    valid_lower='',valid_upper='',frac_min='',frac_max='')
                continue
            low=min(zero,default=0.)<-1.e-12
            high=max(zero,default=0.)>1.e-12
            yield 'bounds',dict(**base,min_o=o.min(),max_o=maxo,min_residual=h.min(),
                    max_residual=h.max(),pos_lower_unbounded=int(low),pos_upper_unbounded=int(high),
                    valid_lower=min(v[4] for v in constrained),valid_upper=max(v[4] for v in constrained),
                    frac_min=min(v[4]/v[3] for v in constrained),
                    frac_max=max(v[4]/v[3] for v in constrained))
            for measure in ['amount','fraction']:
                for bound,func in [('min',min),('max',max)]:
                    def target(v):
                        return v[4] if measure=='amount' else v[4]/v[3]
                    i,j,w,orig,val=func(constrained,key=target)
                    first,second=[labels[selected[q]] for q in [i,j]]
                    yield 'examples',dict(**base,measure=measure,bound=bound,
                       bin1=first['bin'],edge1=first['edge'],weight1=w,bin2=second['bin'],
                       edge2=second['edge'],weight2=1.-w,observed=orig,residual=val,ratio=val/orig)


def run():
    ref,z=t.m.collect()
    steps,pieces=b.paths(t.prepare(ref,z))
    rows={k:[] for k in TABLES}
    for data in [track(steps,pieces),uncertainties(steps,ref.blocks),bounds(steps)]:
        for key,row in data:
            rows[key].append(row)
    a.finish(rows,'thin_scan_')


if __name__=='__main__':
    run()
