"""X3c. Exactly partition the unmodified mass comparison by exposure to Planck holes."""
from time import monotonic
import numpy as np
import pandas as pd
from .planck_checks import joins,JOINT,WINDOWS,maps,COHORTS,load,OUT,designs,Effect,combine,flatten
from .planck_holes import read,CUTS
from .matched_literal import direct_pairs
from .matched_rank import Contrast
from .measure import sky_blocks

MARKS=['logM','bcg','distance','MV_mf','cib4_core','tsznull_core']
BANDS=['long','330','400']
MAPS=['MV','baseline','gap','curl','diff_f150_f090']


def split(q,v,distance,cut):
    """Conditional high minus low with fixed original weights. M only, no optical tilt."""
    i,j,w=direct_pairs(q.assign(mass=q.logM))
    b=sky_blocks(q.ra.values,q.dec.values)
    np.testing.assert_equal(b[i],b[j])
    cells,group=np.unique(b[i],return_inverse=True)
    k=np.searchsorted(cells,b)
    k[~np.isin(b,cells)]=0
    w/=w.sum()
    y=v.to_numpy()
    near=distance<=cut
    high=near[i]
    low=near[j]
    groups={'far':~high&~low,'high':high&~low,'low':~high&low,'both':high&low,
            'any':high|low,'one':high^low,'full':np.ones(len(w),bool)}
    out={}
    positive={}
    B=len(cells)
    for label,sel in groups.items():
        u=w*sel
        a=np.bincount(i,weights=u,minlength=len(q))
        h=np.bincount(j,weights=u,minlength=len(q))
        score=np.bincount(group,weights=u,minlength=B)
        total=score.sum()
        for parts,sign in [(out,a-h),(positive,.5*(a+h))]:
            z=np.column_stack([np.bincount(k,weights=sign*x,minlength=B) for x in y.T])
            m=z.sum(axis=0)/total
            parts[label]=total,Effect(m,(z-score[:,None]*m)/total,cells)
    for table in [out,positive]:
        intercept=table['full'][1].m
        check=sum(table[key][0]*table[key][1].m for key in ('far','high','low','both'))
        np.testing.assert_allclose(intercept,check,atol=1.e-10)
        for first,last in [('any','far'),('both','far'),('high','low')]:
            a,h=table[first][1],table[last][1]
            table[first+'-'+last]=(np.nan,Effect(a.m-h.m,a.z-h.z,cells))
    f=Contrast(q,key='logM').evaluate(v)
    np.testing.assert_allclose(out['full'][1].m,f.mean,atol=1.e-11)
    np.testing.assert_allclose(out['full'][1].z,f.scores,atol=1.e-11)
    return out,positive


def pool(store):
    var=pd.read_csv(OUT/'pr4_gaussian_se.csv').query(
        'noise=="isotropic" & field=="MV" & ordering=="M"').set_index(['sample','band'])
    ans=[]
    for (kind,cut,which),data in store.items():
        for t in BANDS:
            w=[1./var.loc[(k,t),'model_se']**2 for k in data]
            m=[]
            keys=[p+'_'+t for p in MAPS]
            for names,e in data.values():
                j=[names.index(h) for h in keys]
                m.append(Effect(e.m[j],e.z[:,j],e.b))
            r=combine(m,w)
            ans.extend(flatten(r,keys,dict(sample='pooled',area='joint',ordering='M',
                         cut=cut,component=which,kind=kind)))
    return ans


def run():
    start=monotonic()
    a,g=load()
    a['distance']=read(a)
    alms=maps(which=JOINT)
    rows=[]
    store={}
    for key,area in [('main','distant')]+[(key,'joint') for key in COHORTS]:
        group=joins(a,g,key,area,alms)
        q=group.q
        dist=q.distance.values
        v=group.v.assign(distance=dist)
        cols=[k for k in MARKS+[p+'_'+b for p in MAPS for b in BANDS] if k in v]
        v=v[cols]
        for cut in CUTS:
            info=dict(sample=key,area=area,cut=cut)
            for label,k in [('far',dist>cut),('near',dist<=cut)]:
                x=q[k].reset_index(drop=True)
                y=v[k].reset_index(drop=True)
                orders=['M','M_at_B','B_at_M'] if key=='main' and len(x)>=7000 else ['M']
                for tag,d in designs(x,orders):
                    u=d.evaluate(y)
                    e=Effect(u.mean,u.scores,u.block)
                    h=dict(**info,kind='rematch',component=label,ordering=tag,
                           n=len(x),pairs=d.meta['pairs'],support=d.meta.get('supported',d.meta.get('support')))
                    rows.extend(flatten(e,cols,h))
                    if area=='joint' and tag=='M':
                        store.setdefault(('rematch',cut,label),{})[key]=(cols,e)
            if cut==45:
                continue
            results=split(q,v,dist,cut)
            for kind,table in zip(['fixed','mean'],results):
                for label,(frac,e) in table.items():
                    meta=dict(**info,kind=kind,component=label,ordering='M',share=frac)
                    rows.extend(flatten(e,cols,meta))
                    if area=='joint':
                        store.setdefault((kind,cut,label),{})[key]=(cols,e)
        print(key,area,len(rows),round(monotonic()-start,1),flush=True)
    assert all(len(d)==4 for d in store.values())
    rows.extend(pool(store))
    df=pd.DataFrame(rows)
    df.to_csv(OUT/'pr4_edges.csv',index=False,float_format='%.12g')
    h=df.query('sample=="pooled" & field=="gap_330" & kind!="mean"')
    print(h[['cut','kind','component','value','se','t']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
