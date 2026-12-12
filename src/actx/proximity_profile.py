"""W3e. Dependence on the angular cut, pair information and controls for a scale search."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .proximity_stats import read,project,SETS,SCALES,INTERVALS,KEYS,OUT,holm
from .edge_class_stats import describe
from .edge_robust import diff
from .edge_profile import vector,shape,groups,covariance
from .edge_project import contrast,BANDS

RANGES=[(i,i+1) for i in range(3,15)]+[(15.,20.),(20.,25.),(25.,30.),(30.,45.),(45.,60.)]
THRESHOLDS=[.0005,.001,.002,.003,.005,.0075,.01,.015,.02,.025]


def weighting(f,tag,j,z):
    g,h=[contrast(*BANDS[s]) for s in KEYS[tag]]
    # Precision proxy uses only geometry and marginal radial marks in the assignment null.
    # Protect against a single channel determining the sample. No observed signal fit.
    v=f['cov']
    power=np.array([np.einsum('ntij,i,j->nt',v,k,k) for k in [g,h]])
    weights=f['noise'][:,:,j,z]
    risk=(weights*power.sum(axis=0)).sum(axis=1)
    score=1./risk
    yield 'optical',f['n']
    yield 'equal',np.ones(len(score))
    yield 'pairs',np.min(f['edges'],axis=1)
    yield 'information',score
    yield 'capped',np.minimum(score,np.median(score))


def angular(f,tag,j):
    samples=[.001,.002,.005,.01,.02]
    fine=np.stack([contrast(*limits) for limits in RANGES],axis=1)
    y,v=project(f,j,fine)
    for d in samples:
        z=INTERVALS.index((0.,d))
        for a,(lo,hi) in enumerate(RANGES):
            yield dict(d=d,lo=lo,hi=hi,**describe(y[:,a,z],f['n']))


def cuts(f,tag,j):
    for ref in [(60.,120.),(45.,90.),(90.,120.)]:
        g=contrast(*BANDS[KEYS[tag][1]],ref=ref)
        for a in [3.,4.,5.,6.,7.]:
            p=contrast(a,8.,ref=ref)
            y,v=project(f,j,np.column_stack([p,g]))
            for d in [.001,.002,.005,.01,.02]:
                z=INTERVALS.index((0.,d))
                try:
                    r,_=diff(y[:,:,z],f['n'])
                except ValueError:
                    r=dict(valid=False)
                yield dict(d=d,reference=ref[0],cut=a,**r)


def family(f,tag,j,y):
    for d in THRESHOLDS:
        z=INTERVALS.index((0.,d))
        values={}
        for k in SCALES[1:]:
            a=vector(y[:,SCALES.index(k),z],f['n']/f['n'].sum())
            if min(a[0][::2])>0.:
                values[k]=shape(*a)['rho']
        for u,v in combinations(values,2):
            x,s=values[u]
            y0,t=values[v]
            se=np.sqrt(covariance(s-t))
            stat=(x-y0)/se
            g=len(s)
            row=dict(survey=tag,weight=['main','raw'][j],d=d,first=u,second=v,groups=g,gap=x-y0,se=se,
                     t=stat,p=2.*student.sf(abs(stat),g-1))
            yield row,pd.Series((s-t)/se*np.sqrt(g/(g-1)),index=f['block'])


def maximum(family,draws=32768):
    rows=pd.DataFrame([w[0] for w in family])
    rows['holm']=holm(rows.p.values)
    S=pd.concat([w[1] for w in family],axis=1).fillna(0.).values
    rng=np.random.default_rng(63777)
    m=[]
    for i in range(draws//1024):
        signs=2*rng.integers(0,2,size=(1024,len(S)),dtype=np.int8)-1
        m.append(abs(signs@S).max(axis=1))
    tail=np.concatenate(m)[:,None]>=abs(rows.t.values)
    rows['maximum']=(1.+tail.sum(axis=0))/(1.+draws)
    return rows


def run():
    curves=[]
    masks=[]
    scale=[]
    broad=[]
    weights=[]
    for tag in SETS:
        f=read(tag)
        for j,name in enumerate(['main','raw']):
            key=dict(survey=tag,weight=name)
            y,v=project(f,j)
            curves.extend(dict(**key,**g) for g in angular(f,tag,j))
            masks.extend(dict(**key,**g) for g in cuts(f,tag,j))
            scale.extend(family(f,tag,j,y))
            for d in [.001,.002,.005,.01]:
                z=INTERVALS.index((0.,d))
                q=y[:,[SCALES.index(k) for k in KEYS[tag]],z]
                for label,u in weighting(f,tag,j,z):
                    r,s=diff(q,u)
                    weights.append(dict(**key,d=d,method=label,**r))
                    if label=='optical':
                        for grouping,H in groups(s[:,None],f['block']):
                            se=np.sqrt(covariance(H)[0,0])
                            t=r['gap']/se
                            broad.append(dict(**key,d=d,**grouping,groups=len(H),se=se,t=t,
                                              p=2.*student.sf(abs(t),len(H)-1)))
    family_tab=maximum(scale)
    for name,df in dict(profile=pd.DataFrame(curves),angular=pd.DataFrame(masks),search=family_tab,
                        errors=pd.DataFrame(broad),weighting=pd.DataFrame(weights)).items():
        df.to_csv(OUT/f'proximity_{name}.csv',index=False,float_format='%.12g')
    print(len(family_tab),family_tab.sort_values('p').head(4).to_string(index=False))


if __name__=='__main__':
    run()
