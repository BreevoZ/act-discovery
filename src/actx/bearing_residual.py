"""Z40b. Joint diagnostic for an exploratory search over all tabulated residuals."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import bearing_stats as a
from .inference import group_sum,holm

b,m,s=a.b,a.m,a.s
DRAWS=9999
SEED=2982436


def series(area,base,angles):
    for name in ['fields','matrix','angles']:
        df=pd.read_csv(s.OUT/('circle_'+name+'.csv'))
        rows=df[(df.area==area)&(df.part=='residual')]
        for row in rows.itertuples(index=False):
            f=m.t.FIELDS.index(row.field)
            d=m.NAMES.index(row.design)
            meta=dict(kind=name,area=area,field=row.field,design=row.design)
            if name=='matrix':
                idx=list(m.OFFSETS).index(row.gate),d,2,m.column(row.field)+1+list(m.OFFSETS).index(row.tag),2
                value,u=base[2:]
                meta.update(gate=row.gate,tag=row.tag)
            else:
                idx=d,m.WIN.index(row.window),f,b.PROJ.index(row.projection),2
                meta.update(projection=row.projection,window=row.window)
                value,u=base[:2]
                if name=='angles':
                    value,u=angles
                    idx=(list(b.x.EDGES).index(row.inner),)+idx
                    meta.update(inner=row.inner)
            y=value[idx]
            score=u[(slice(None),)+idx]
            se=s.scale(score)
            if max(abs(row.value-y),abs(row.se-se))>1.e-12:
                raise ArithmeticError(('row mismatch',meta))
            yield meta,y,score


def subset(area,base):
    """Hold selection at zero, omit each tag from the mean displaced residual."""
    y,u=base[2:]
    j=m.column('clean')
    idx=0,m.NAMES.index('local'),2,slice(j+2,j+1+m.SHIFTS),2
    z=y[idx]
    w=u[(slice(None),)+idx]
    for i,v in enumerate(m.OFFSETS[1:]):
        for name,r in [('single',np.eye(len(z))[i]),('omit',(1.-np.eye(len(z))[i])/(len(z)-1))]:
            yield dict(area=area,field='clean',offset=v,mode=name,**s.inference(z@r,w@r))


def gather(z,prior):
    original=prior['block']
    summary=[]
    terms=[]
    scores=[]
    support=[]
    for area in m.t.CAPS:
        k,data,sep=b.terms(z,prior,area)
        use=np.isin(original,k)
        np.testing.assert_array_equal(original[use],k)
        support.append(use)
        base=b.baseline(data)
        part=b.angular(data,sep)
        summary.extend(subset(area,base))
        for meta,y,u in series(area,base,part):
            terms.append(dict(**meta,value=y))
            c=np.zeros(len(original))
            c[use]=u
            scores.append(c)
    return original,np.column_stack(support),pd.DataFrame(terms),np.stack(scores,axis=-1),summary


def sample(z,kind,seed,draws=DRAWS):
    rng=np.random.default_rng(seed)
    n=len(z)
    maxima=[]
    power=[]
    for start in range(0,draws,256):
        size=min(draws-start,256),n
        w=rng.normal(size=size) if kind=='normal' else 2.*rng.integers(0,2,size=size)-1.
        t=w@z
        maxima.append(abs(t).max(axis=1))
        power.append((t*t).mean(axis=1))
    return np.concatenate(maxima),np.concatenate(power)


def grouped(g,blocks,support,meta,score,width,offset):
    labels=s.a.merge_blocks(blocks,width,offset)
    counts=np.array([len(np.unique(labels[k])) for k in support.T])
    n=counts[(meta.area=='west').values.astype(int)]
    h=group_sum(score,labels)
    raw=np.linalg.norm(h,axis=0)
    keep=raw>1.e-14
    z=h[:,keep]/raw[keep]
    n=n[keep]
    x=meta.loc[keep].copy()
    x['se']=raw[keep]*np.sqrt(n/(n-1.))
    y=x.value.values/x.se.values
    x['groups']=n
    x['t']=y
    x['p']=2.*student.sf(abs(y),n-1)
    x['holm']=holm(x.p.values)
    tmax=np.max(abs(y))
    power=(y*y).mean()
    extras=[]
    for j,kind in enumerate(['normal','sign']):
        l,r=sample(z,kind,[SEED,g,j])
        adj=(1.+DRAWS-np.searchsorted(np.sort(l),abs(y),side='left'))/(1.+DRAWS)
        x[kind]=adj
        extras.append(dict(width=width,offset=offset,groups=counts[0],west=counts[1],
              total=len(keep),used=len(n),seed=SEED,draws=DRAWS,kind=kind,maximum=tmax,
              single=x.p.min(),holm=x.holm.min(),q95=np.quantile(l,.95),max_p=adj.min(),
              mean_square=power,mean_95=np.quantile(r,.95),mean_p=(1.+np.sum(r>=power))/(DRAWS+1.)))
    return x.sort_values('p').to_dict('records'),extras


def run():
    z,prior=b.x.collect(read_only=True)
    orig,support,meta,score,choices=gather(z,prior)
    out=dict(search=[],family=[],shifts=choices)
    for j,(width,offset) in enumerate(s.a.GEO):
        rows,summary=grouped(j,orig,support,meta,score,width,offset)
        if not j:
            out['search'].extend(rows)
        out['family'].extend(summary)
        print(width,offset,summary[0]['used'],rows[0]['t'],summary[0]['max_p'],summary[0]['mean_p'])
    a.finish(out)


if __name__=='__main__':
    run()
