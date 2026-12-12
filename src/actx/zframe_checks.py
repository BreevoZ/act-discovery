"""V6. Alternative calibrations, modest offsets, spec placebo and dual-frame profiles."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .balance import joint
from .ratios import fieller
from .zframe_analysis import (parents,load,arrays,align,wings,orient,variables,select,design,
                             VEDGE,CONTROL,OUT,RINGS,TEST,holm)


def record(q,y,d,variant):
    f=d.evaluate(y)
    for r in RINGS:
        header=r+'_test_'
        cols={}
        for name in y:
            if name.startswith(header):
                j=f.names.index(name)
                field=name[len(header):]
                cols[field]=f.mean[j]
                cols[field+'_se']=f.se[j]
        yield dict(variant=variant,ring=r,n=len(q),support=d.meta['support'],
                   pairs=d.meta['pairs'],blocks=len(f.block),ess=d.meta['endpoint_ess'],
                   pct_positive=d.degree[q.e.values>0.].sum()/2.,dm=d.net@q.logM.values,
                   dB=d.net@q.bcg.values,de=d.net@q.e.values,**cols)


def cuts(q):
    yield 'main',np.ones(len(q),bool)
    yield 'e_positive',q.e.values>0.
    yield 'e_negative',q.e.values<0.
    yield 'mild',q.abs_e.values<.02
    yield 'large',q.abs_e.values>=.02
    yield 'high',q.z.values>.7
    yield 'low',q.z.values<=.7
    yield 'source1',q.source.values==1
    yield 'source2',q.source.values==2
    yield 'match025',q.d1.values<.25
    yield 'guard',q.guard30.values>=.9
    yield 'N68',q.Ngal.values<=8
    yield 'N9plus',q.Ngal.values>=9


def alternatives(q):
    yield 'B_order',dict(ordering='bcg')
    yield 'no_extra',dict(extra=None)
    yield 'no_B',dict(style='z')
    yield 'raw',dict(style='raw',extra=None)
    yield 'fine',dict(style='fine')
    yield 'free_sign',dict(same=False)
    yield 'guard_cal',dict(extra=CONTROL+['guard8','guard30'])
    yield 'mags',dict(extra=CONTROL+['zmag','w1mag'])
    yield 'close_e',dict(restriction=lambda i,j:abs(q.e.values[i]-q.e.values[j])<.01)
    yield 'close_z',dict(restriction=lambda i,j:abs(q.z.values[i]-q.z.values[j])<.01)


def combine(q,y):
    flags=[q.e.values>0.,q.e.values<0.]
    fits=[design(q[k].reset_index(drop=True)).evaluate(y[k]) for k in flags]
    pooled=design(q).evaluate(y)
    for r in TEST:
        fields=[r+'_test_'+s for s in ('odd','even')]
        m,S,b=joint(fits,fields)
        g,U,h=joint([pooled],fields)
        for label,x,v in [('pooled',g[:,0],U[:,:,0]),('equal',m.mean(axis=1),S.mean(axis=2)),
                          ('sign_gap',m[:,0]-m[:,1],S[:,:,0]-S[:,:,1])]:
            B=len(v)
            C=v.T@v*B/(B-1.)
            kind,lo,hi=fieller(x[0],x[1],C,B)
            yield dict(ring=r,method=label,blocks=B,odd=x[0],odd_se=np.sqrt(C[0,0]),
                       even=x[1],even_se=np.sqrt(C[1,1]),cov=C[0,1],ratio=x[0]/x[1],
                       kind=kind,endpoint1=lo,endpoint2=hi)


def profiles(q,loaded,frames,variant):
    """Profile G in both reference frames. Orient positive v toward WH from spec in both."""
    sign=align(q.e.values)
    d=design(q)
    v={}
    for frame,z in zip(frames,loaded):
        for key in RINGS:
            for j,(lo,hi) in enumerate(zip(VEDGE[:16],VEDGE[1:17])):
                g,r,s=wings(*z,key,(lo,hi))
                for name,y in [('tracer',(g-r)/s),('random',r/s)]:
                    o,m=orient(y,sign)
                    for side,x in [('positive',m+.5*o),('negative',m-.5*o),('odd',o),('even',m)]:
                        v[(frame,key,j,name,side)]=x
    columns=list(v)
    matrix=pd.DataFrame(np.column_stack(list(v.values())))
    f=d.evaluate(matrix)
    for k,(frame,key,j,name,side) in enumerate(columns):
        yield dict(sample=variant,frame=frame,ring=key,vlo=VEDGE[j],vhi=VEDGE[j+1],
                   field=name,side=side,estimate=f.mean[k],se=f.se[k],mean=matrix[k].mean(),
                   t=f.mean[k]/f.se[k],n=len(q),support=d.meta['support'],blocks=len(f.block))


def run():
    a=parents()
    k=select(a)
    q=a[k].reset_index(drop=True)
    u=load(a)
    z=arrays(u,k)
    y=variables(z,align(q.e.values),rings=RINGS)
    out=[]
    for key,ok in cuts(q):
        table=q[ok].reset_index(drop=True)
        out.extend(record(table,y[ok],design(table),key))
    for key,options in alternatives(q):
        out.extend(record(q,y,design(q,**options),key))
    d=design(q)
    # Identical signs within a pair. Equalize total weights of both signs after separate tilts.
    pd.DataFrame(combine(q,y)).to_csv(OUT/'zframe_ratio.csv',index=False,float_format='%.12g')
    for key,mask in [('spec',a.spec.values==1),('tiny',(a.spec.values==0)&(a.abs_e.values<.005)),
                     ('bigger',(a.spec.values==0)&(a.abs_e.values>=.005)&(a.abs_e.values<.05))]:
        table=a[mask].reset_index(drop=True)
        b=variables(arrays(u,mask),align(table.e.values),rings=RINGS)
        out.extend(record(table,b,design(table),key))
    edges=k&a.z.between(.51,.93).values&(a.ref.values<=.93)
    m=a[edges].reset_index(drop=True)
    s=arrays(u,edges)
    del u
    w=arrays(load(a,'wh'),edges)
    for h,x in [('edge_spec',s),('edge_wh',w)]:
        out.extend(record(m,variables(x,align(m.e.values),rings=RINGS),design(m),h))
    profile=list(profiles(m,[s,w],['ref','wh'],'both'))
    del w,s
    for choice,title in [(0,'unweighted'),(3,'ntile3'),(4,'no_imaging')]:
        b=variables(arrays(load(a,'ref',choice),k),align(q.e.values),rings=RINGS)
        out.extend(record(q,b,d,title))
    table=pd.DataFrame(out)
    table['t']=table.odd/table.odd_se
    table['p']=2.*t.sf(abs(table.t),table.blocks-1.)
    table['holm']=holm(table.p.values)
    print(table[table.ring.isin(TEST)].pivot(index='variant',columns='ring',
                                      values=['odd','odd_se','even','back_odd']).round(4).to_string(),flush=True)
    table.to_csv(OUT/'zframe_checks.csv',index=False,float_format='%.12g')
    profile=pd.DataFrame(profile)
    profile['p']=2.*t.sf(abs(profile.t),profile.blocks-1.)
    profile['holm']=holm(profile.p.values)
    profile.to_csv(OUT/'zframe_profiles.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
