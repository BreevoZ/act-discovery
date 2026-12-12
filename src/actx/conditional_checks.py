"""W1. Survey and partition variants along with larger-scale and shared score covariances."""
from time import monotonic
import argparse
import hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .conditional_analysis import load,optical,design,components,estimate,TRACERS,OUT,RINGS,BASE
from .conditional_data import FOLDER
from .trace_distance import distance
from .measure import sky_blocks

SLICES={'test':BASE,'first':(.01,.025,.065,np.inf),'second':(.025,.05,.065,np.inf),
        'near':(0.,.01,.065,np.inf),'tail':(.05,.065,.08,np.inf),
        'broad':(0.,.05,.065,np.inf),'local':(.01,.05,.065,.10),'wider':(.01,.05,.08,np.inf),
        'remote':(.065,.08,.10,np.inf),'remote2':(.08,.10,.15,np.inf)}


def merge_blocks(b,width=12.,offset=0.):
    lat=(b//1000+.5)*6.-90.
    cols=np.maximum(1,np.rint(60*np.cos(np.deg2rad(lat))))
    ra=360.*((b%1000)+.5)/cols
    return sky_blocks(ra,lat,width,offset)


def grouped(scores,width,offset):
    h=scores.copy()
    h['cell']=merge_blocks(h.block.values,width,offset)
    return h.groupby('cell')[['score','norm_score','total']].sum()


def broad_test(row,s):
    for width in [6.,12.,18.,24.,36.]:
        for off in ([0.] if width==6. else [0.,width/2.]):
            d=grouped(s,width,off)
            g=len(d)
            scale=g/(g-1.)
            sd=np.sqrt((d.score.values**2).sum()*scale)
            se=np.sqrt((d.norm_score.values**2).sum()*scale)
            stat=row['value']/sd
            yield dict(width=width,offset=off,groups=g,max_weight=d.total.max(),se=sd,norm_se=se,
                       t=stat,p=student.cdf(stat,g-1),max_score=max(abs(d.norm_score.values))/se)


def summary(q,d,y):
    s,f,k=estimate(d,y)
    info=dict(**s,n=len(q),support=d.meta['support'],pairs=d.meta['pairs'],
              ess=d.meta['endpoint_ess'],bias=d.meta['max_bias'],max_weight=d.meta['max_endpoint'],
              dm=d.net@q.logM.values,dB=d.net@q.bcg.values,dz=d.net@q.z.values)
    h=pd.DataFrame(f).set_index('field')
    for tag in ['signal','remote','near_part','ref_part','total','informed']:
        row=h.loc[tag]
        info.update({tag:row.estimate,tag+'_se':row.se,tag+'_mean':row.average})
    return info,k


def variants(q,y,t):
    yield 'raw_m',q,y,dict(style='raw',extra=[])
    yield 'B_at_m',q,y,dict(ordering='bcg')
    yield 'brightness',q,y,dict(extra=['sz','sb','zmag','w1mag'])
    yield 'radius',q,y,dict(extra=['sz','sb','logR'])
    a=q.assign(occ=np.log1p(y['total']),occ2=np.log1p(y['total'])**2)
    yield 'angular',a,y,dict(extra=['sz','sb','occ','occ2','Nangular'])
    yield 'small_dz',q,y,dict(restriction=lambda i,j:abs(q.z.values[i]-q.z.values[j])<.004)
    yield 'close',q,y,dict(restriction=lambda i,j:distance(q,i,j)<60.)
    yield 'far',q,y,dict(restriction=lambda i,j:distance(q,i,j)>=60.)
    edge=(q.dec+90.)%6.
    lat=(np.floor((q.dec+90.)/6)+.5)*6.-90.
    nx=np.maximum(1,np.rint(60*np.cos(np.deg2rad(lat))))
    coord=q.ra.values*nx/360.
    lon=(coord%1.)*6.
    dense=np.percentile(y['total'],60.)
    v=q.region.values
    qstat=pd.DataFrame(dict(region=v,occupied=(y['total']>0.).astype(float),total=y['total']))
    g=qstat.groupby('region')
    central=(edge.values>.55)&(edge.values<5.45)&(lon>.70)&(lon<5.30)
    selections={'spec':q.spec.values==1,'photo':q.spec.values==0,'source1':q.source.values==1,
                'source2':q.source.values==2,'N67':q.Ngal.values<=7,'N8':q.Ngal.values>=8,
                'lower':q.z.values<q.z.median(),'higher':q.z.values>=q.z.median(),
                'occupied':y['total']>0.,'dense':y['total']>=dense,'interior':central,
                'covered':g.occupied.transform('mean').values>=.88,
                'dense_cell':g.total.transform('mean').values>=np.median(g.total.mean())}
    for name,k in selections.items():
        if k.sum()<2000 or len(np.unique(v[k]))<12:
            continue
        yield name,q[k].reset_index(drop=True),{j:w[k] for j,w in y.items()},{}


def run(resume=False):
    a=optical()
    rows=[]
    checks=[]
    geo=[]
    start=monotonic()
    folder=Path(__file__).parent
    signature=hashlib.sha256()
    for name in ['conditional_checks','conditional_analysis','conditional_counts','conditional_data','balance']:
        signature.update((folder/(name+'.py')).read_bytes())
    work=FOLDER/('checks_'+signature.hexdigest()[:18])
    work.mkdir(exist_ok=True)
    def checkpoint(name,source,position,output):
        f=work/(name+'.csv')
        if resume and f.exists() and f.stat().st_mtime_ns>=source.stat().st_mtime_ns:
            output.extend(pd.read_csv(f,float_precision='round_trip').to_dict('records'))
            return True
        if position is not None:
            tmp=f.with_suffix('.tmp')
            pd.DataFrame(output[position:]).to_csv(tmp,index=False,float_format='%.17g')
            tmp.replace(f)
            print(name,len(output)-position,round(monotonic()-start,1),flush=True)
        return False
    for tag in TRACERS:
        q,counts=load(a,tag)
        d=design(q)
        src=FOLDER/(tag+'_main.npz')
        for ring in RINGS:
            first=len(rows)
            name=tag+'_ring_'+ring
            if ring!='field' and checkpoint(name,src,None,rows):
                continue
            for label,u in SLICES.items():
                if label in ('remote2','remote','local','wider') and ring not in ('field','far'):
                    continue
                x=components(counts,ring,u)
                if np.sum(x['ex'])==0.:
                    continue
                info,k=summary(q,d,x)
                rows.append(dict(survey=tag,ring=ring,band=label,side='both',**info))
                if ring=='field' and label=='test':
                    geo.extend(dict(survey=tag,**i) for i in broad_test(info,k))
                    checks.append(dict(survey=tag,variant='base',**info))
            if ring!='field':
                checkpoint(name,src,first,rows)
        for side in ['front','back']:
            y=components(counts,side=side)
            info,k=summary(q,d,y)
            rows.append(dict(survey=tag,ring='field',band='test',side=side,**info))
        y=components(counts)
        q['Nangular']=y['total']
        del counts
        for choice in ['raw','no_sys']+(['deep'] if tag in ('elg','lrg') else []):
            b,w=load(a,tag,choice)
            np.testing.assert_array_equal(q.id.values,b.id.values)
            info,k=summary(q,d,components(w))
            checks.append(dict(survey=tag,variant=choice,**info))
            del b,w
        del d
        for key,g,u,options in variants(q,y,tag):
            name=tag+'_alt_'+key
            if checkpoint(name,src,None,checks):
                continue
            h=design(g,**options)
            info,k=summary(g,h,u)
            checks.append(dict(survey=tag,variant=key,**info))
            checkpoint(name,src,len(checks)-1,checks)
            del h
        print(tag,len(rows),len(checks),round(monotonic()-start,2),flush=True)
    for name,v in [('rings',rows),('checks',checks),('regions',geo)]:
        pd.DataFrame(v).to_csv(OUT/f'conditional_{name}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--resume',action='store_true')
    run(p.parse_args().resume)
