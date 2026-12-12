"""W3a. Diagnose where the W2 differences change, on a fixed path between estimands."""
from time import monotonic
import numpy as np
import pandas as pd
from .tracer_pair import load,optical,SETS,COLORS,OUT
from .conditional_analysis import design,covariance
from .conditional_margin import load as earlier,interval_counts,statistic,ratio_fit
from .tracer_compare import select


def odds(q,a,r):
    d=design(q,retain=True)
    x,v=statistic(a,r,d.i,d.j)
    f,h=ratio_fit(d,pd.DataFrame(dict(x=x,v=v)))
    return dict(targets=len(q),support=d.meta['support'],pairs=d.meta['pairs'],
                estimate=f.loc['x','norm'],se=f.loc['x','norm_se'],active=f.loc['x','active']),h.x


def steps(a,tag,j):
    red,elg,lo,hi=SETS[tag]
    q,x=earlier(a,[red,elg][j])
    n,m=interval_counts(x,'field')
    del x
    yield 'full',odds(q,n,m)
    z=q.z.between(round(lo+.02,6),round(hi-.02,6)).values
    yield 'targets',odds(q[z],n[z],m[z])
    v,y,b=load(a,tag,weight='native')
    idx=pd.Index(q.id).get_indexer(v.id)
    assert np.all(idx>=0)
    yield 'cells',odds(v,n[idx],m[idx])
    u=y[:,2:4].sum(axis=1)
    yield 'spectra',odds(v,u[:,0,j],u[:,1,j])
    f,g,_=select(v,y,b)
    yield 'occupied',odds(f,g[:,0,j],g[:,1,j])
    f,g,_=select(*load(a,tag))
    yield 'balanced',odds(f,g[:,0,j],g[:,1,j])


def run():
    start=monotonic()
    a=optical()
    rows=[]
    scores={}
    for tag in SETS:
        for j,k in enumerate(COLORS):
            for level,(r,s) in steps(a,tag,j):
                rows.append(dict(survey=tag,color=k,level=level,**r))
                scores[tag,k,level]=s
            print(tag,k,round(monotonic()-start,1),flush=True)
    f=pd.DataFrame(rows).set_index(['survey','color','level'])
    levels=list(f.index.get_level_values('level').unique())
    def difference(x,y):
        return x.subtract(y,fill_value=0.)
    comp=[]
    for tag in SETS:
        estimates={k:pd.Series({s:f.loc[(tag,k,s),'estimate'] for s in levels}) for k in COLORS}
        for k in list(COLORS)+['gap']:
            if k=='gap':
                values=estimates['red']-estimates['elg']
                H={s:difference(scores[tag,'red',s],scores[tag,'elg',s]) for s in levels}
                for level in levels:
                    comp.append(dict(survey=tag,measure=k,left=level,right='zero',change=values[level],
                               se=np.sqrt(covariance(H[level].values))))
            else:
                values=estimates[k]
                H={s:scores[tag,k,s] for s in levels}
            for u,v in list(zip(levels[1:],levels[:-1]))+[('balanced','full')]:
                comp.append(dict(survey=tag,measure=k,left=u,right=v,change=values[u]-values[v],
                            se=np.sqrt(covariance(difference(H[u],H[v]).values))))
    f.reset_index().to_csv(OUT/'tracer_ladder.csv',index=False,float_format='%.12g')
    pd.DataFrame(comp).to_csv(OUT/'tracer_steps.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
