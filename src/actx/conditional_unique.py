"""W2b. Remove earlier spectroscopic neighbors and measure contrasts on disjoint galaxies."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from .conditional_analysis import design,covariance
from .conditional_margin import statistic,anchors,ratio_fit
from .conditional_counts import angular,weighted,ARCMIN,xyz,optical
from .conditional_data import spectra,population,TRACERS,OUT
from .initial_pairs import table
from .lensing import mask_values

RAD2=2*np.sin(ARCMIN/60.)


class Earlier:
    def __init__(self):
        self.surveys=[]

    def match(self,c):
        v=xyz(c.ra.values,c.dec.values)
        z=c.z.values
        ok=np.ones(len(c),bool)
        overlap=[]
        for name,sky,depth in self.surveys:
            dist,k=sky.query(v,k=1,distance_upper_bound=RAD2,workers=5)
            close=np.isfinite(dist)
            ok[close]=False
            u=(z[close]-depth[k[close]])/(1.+z[close])
            overlap.append(dict(earlier=name,n=len(v),hits=close.sum(),fraction=close.mean(),
                                within_001=(abs(u)<.001).sum(),within_01=(abs(u)<.01).sum(),
                                over_05=(abs(u)>.05).sum()))
        return ok,overlap

    def add(self,name,c):
        self.surveys.append((name,cKDTree(xyz(c.ra.values,c.dec.values)),c.z.values.copy()))


def intervals(q,c):
    z=anchors(q.z.values)
    x=angular(q.assign(z=z),c,weighted(c,['main']),angles=np.array([8.,30.,60.]),
              cuts=np.array([.01,.05,.065]))[...,0].sum(axis=3)
    return x[:,1:,1],x[:,1:,3]


def measure(q,y,d):
    a,r=y
    v={}
    for j,key in enumerate(['field','far']):
        v[key],v[key+'_info']=statistic(a[:,j],r[:,j],d.i,d.j)
    if min(v['field_info'].sum(),v['far_info'].sum())==0.:
        return None,None
    f,g=ratio_fit(d,pd.DataFrame(v))
    k=f.loc['field'].to_dict()
    diff=g.field.values-g.far.values
    k.update(systems=len(q),support=d.meta['support'],pairs=d.meta['pairs'],dm=d.net@q.logM.values,
             far=f.loc['far','norm'],far_se=f.loc['far','norm_se'],gap=k['norm']-f.loc['far','norm'],
             gap_se=np.sqrt(covariance(diff)),effective=(g.field.values@g.field.values)**2/np.sum(g.field.values**4))
    return k,g


def shared(frame,cols=TRACERS):
    x=frame.pivot(index='block',columns='survey',values='field')[cols].fillna(0.)
    W=covariance(x.values)
    return pd.DataFrame([dict(survey=k,other=m,cov=W[i,j],corr=W[i,j]/np.sqrt(W[i,i]*W[j,j]))
                         for i,k in enumerate(cols) for j,m in enumerate(cols)])


def run():
    start=monotonic()
    a=optical()
    a['act']=mask_values('baseline',a.ra.values,a.dec.values)[0]
    b=table()
    a['desi']=a.id.isin(b.id)
    a['v3']=a.id.isin(b[b.ref.between(.48,1.)].id)
    a['pre']=a.z<=1.1
    archive=Earlier()
    overlap=[]
    rows=[]
    tests=[]
    for tag in TRACERS:
        c=spectra(tag)
        good,stats=archive.match(c)
        print(tag,len(c),good.sum(),round(monotonic()-start,1),flush=True)
        overlap.extend(dict(survey=tag,**r) for r in stats)
        archive.add(tag,c)
        q,fresh=population(a,tag,c[good].reset_index(drop=True))
        y=intervals(q,fresh)
        subs={'all':np.ones(len(q),bool),'outside_act':q.act.values<1.e-4,'act':q.act.values>.99,
              'outside_desi':q.pre.values&~q.desi.values,'desi':q.desi.values,
              'outside_v3':~q.v3.values,'photo':q.spec.values==0,'high_z':~q.pre.values}
        # These labels partition positions. The ACT outcome itself is never evaluated here.
        for label,keep in subs.items():
            sub=q[keep].reset_index(drop=True)
            if len(sub)<3000 or sub.region.nunique()<15:
                continue
            d=design(sub,retain=True)
            h,g=measure(sub,tuple(x[keep] for x in y),d)
            if h is None:
                continue
            h.update(survey=tag,subset=label,input_count=len(c),unique_spectra=good.sum())
            rows.append(h)
            if label=='all':
                tests.append(g.rename_axis('block').reset_index().assign(survey=tag))
            del d
        print(tag,'tested',round(monotonic()-start,1),flush=True)
        del q,c,y,fresh
    d=pd.DataFrame(rows)
    k=(d.subset=='all')&(d.survey!='lrg')
    from .matched_analysis import holm
    d['holm_4']=np.nan
    d.loc[k,'holm_4']=holm(d.loc[k,'p'].values)
    print(d[d.subset=='all'][['survey','support','norm','norm_se','t','holm_4']].to_string(index=False))
    cov=shared(pd.concat(tests,ignore_index=True))
    original=shared(pd.read_csv(OUT/'conditional_margin_scores.csv'))
    for name,v in [('unique',d),('overlap',overlap),('shared',pd.concat([
            cov.assign(kind='unique'),original.assign(kind='original')],ignore_index=True))]:
        pd.DataFrame(v).to_csv(OUT/f'conditional_{name}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
