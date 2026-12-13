"""Report the additive contributions and the effects of selecting new positions."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import cluster_partition as q,companion
from .ratios import fieller
from .compact import write_csv
from .inference import holm

cm=q.cm
OUT=q.cd.OUT
PRIMARY=['cmass','low_far','high_far']


def interval(part,all_fit):
    joint=companion.combine(part,all_fit,lambda a,b:dict(num=a[...,0],den=b[...,0]))
    cov,m,df=cm.covariance(joint)
    x,y=joint.value
    kind,lo,hi=fieller(x,y,cov,df+1)
    return dict(component=x,total=y,ratio=x/y,lo=lo,hi=hi,kind=kind,regions=m,
                var_part=cov[0,0],var_all=cov[1,1],cov=cov[0,1])


def contrast(refits):
    for k in ['outside10','outside20','outside30','outside_snr8','clip1','clip2','clip4']:
        yield k,'all'
    yield 'strict20','strict'
    yield 'west_xray','west'
    yield 'west_both','west'
    for k in ['cib4_10','triple_10','tsznull_10']:
        yield k+'_outside20',k
    yield 'cib4_10_outside20','outside20'
    yield 'triple_10_outside20','outside20'


def report(items):
    fits,geo,parts,ratios,compare,reg=[],[],[],[],[],[]
    for tag,(refits,values) in items.items():
        for label,(e,n) in refits.items():
            keys=dict(tag=tag,selection=label,n=n)
            fits.extend(cm.describe(e,keys))
            if label in ('all','outside20','strict20','west_both'):
                geo.extend(cm.describe(e.subset(['slope']),keys,True))
                for j,b in enumerate(e.block):
                    reg.append(dict(**keys,block=b,influence=e.score[j,0],deleted=e.deleted[j,0]))
        for label,e in values.items():
            k=dict(tag=tag,group=label)
            parts.extend(cm.describe(e,k))
            ratios.append(dict(**k,**interval(e,refits['all'][0])))
        for key,base in contrast(refits):
            e=companion.diff(refits[key][0],refits[base][0])
            compare.extend(cm.describe(e,dict(tag=tag,first=key,second=base)))
    f=pd.DataFrame(fits)
    p=pd.DataFrame(parts)
    w=(f.selection=='outside20')&(f.quantity=='slope')&f.tag.isin(PRIMARY)
    if w.sum()!=3:
        raise ValueError('number of tests')
    tail=student.sf(f.loc[w,'t'],f.loc[w,'df'])
    f.loc[w,'positive_p']=tail
    f.loc[w,'adjusted']=holm(tail)
    for label,t in [('fits',f),('regions',reg),('geography',geo),('parts',p),('ratios',ratios),
                   ('differences',compare)]:
        write_csv(OUT/f'cluster_partition_{label}.csv',pd.DataFrame(t))
    print(f.loc[w,['tag','n','value','se','t','positive_p','adjusted','jack_se']].to_string(index=False))
    print(pd.DataFrame(ratios).query("group=='near'")[
                     ['tag','component','total','ratio','lo','hi','kind']].to_string(index=False))


if __name__=='__main__':
    report(q.run())
