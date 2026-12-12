"""W2b. Tracer and independent random diagnostics on the exact V3 target samples."""
from time import monotonic
import numpy as np
import pandas as pd
from astropy.io import fits
from .conditional_analysis import design,estimate,score
from .conditional_counts import angular,cell_cdf,optical
from .conditional_data import spectra,cells,raw,OUT
from .conditional_margin import anchors,ratio_fit,statistic
from .initial_pairs import table
from .trace_analysis import mask

ANGLES=np.array([8.,30.])
CUTS=np.array([.01,.05,.065])


def reference():
    parts=[]
    for j,k in enumerate(['lrg_ngc_random','lrg_sgc_random']):
        with fits.open(raw(k)) as h:
            d=h[1].data
            keep=np.random.default_rng(60413+j).random(len(d))>=1./3.
            parts.append(pd.DataFrame({label:np.array(d[key][keep],float)
                for label,key in [('ra','RA'),('dec','DEC'),('z','Z'),('w','WEIGHT')]}))
    return pd.concat(parts,ignore_index=True)


def count(q,c):
    """W1 uses only spectra inside the same cell. Report raw clipped count as well."""
    w=c.w.values[:,None]
    y=angular(q,c,w,angles=ANGLES,cuts=CUTS)[:,1,:,:,0].sum(axis=2)
    b=cell_cdf(q,c,w,cuts=CUTS)[:,:,:,0].sum(axis=2)
    return score(y[:,1],y[:,3],b[:,1],b[:,3])


def run():
    start=monotonic()
    a=optical()
    b=table()
    take=mask(b,'spec')|mask(b,'photo')
    q=a.merge(b.loc[take,['id','ref','guard30']],validate='one_to_one')
    q=q.assign(region=cells(q))
    assert len(q)==take.sum()
    del b,a
    obs={}
    for source in ['data','random']:
        if source=='data':
            c=spectra('lrg')[['ra','dec','z','w']]
            ratio=c.w.sum()
        else:
            c=reference()
            ratio/=c.w.sum()
        c['region']=cells(c)
        c=c[c.region.isin(q.region)].reset_index(drop=True)
        for base,z in [('catalog',q.z.values),('spectral',q.ref.values),('shared',anchors(q.z.values))]:
            obs[source,base]=count(q.assign(z=z),c)
            print(source,base,len(c),round(monotonic()-start,2),flush=True)
        del c
    np.testing.assert_allclose(ratio,.23167096539529902,rtol=1.e-11)
    rows=[]
    pairs=[]
    fraw=[]
    primary=pd.read_csv(OUT/'trace_primary.csv')
    for key,n in [('spec',1),('photo',0)]:
        for guard in [0.,.9]:
            k=(q.spec.values==n)&(q.guard30.values>=guard)
            m=q[k].reset_index(drop=True)
            d=design(m,extra=[],retain=True)
            if not guard:
                p=primary.query('cohort==@key and ordering=="M_at_B" and window=="separated"').iloc[0]
                np.testing.assert_allclose(d.net@m.logM.values,p.dlogM,atol=1.e-10)
                np.testing.assert_equal(len(m),p.n)
            for base in ['catalog','spectral','shared']:
                raw_fields={}
                for source in ['data','random']:
                    y={h:x[k] for h,x in obs[source,base].items()}
                    r,f,h=estimate(d,y)
                    meta=dict(sample=key,anchor=base,source=source,guard=guard,n=len(m),
                              support=d.meta['support'])
                    rows.append(dict(**meta,**r))
                    raw_fields[source]=y['signal']
                    if base=='shared':
                        u,v=statistic(y['signal'],y['remote'],d.i,d.j)
                        fit,block=ratio_fit(d,pd.DataFrame(dict(test=u,information=v)))
                        pairs.append(dict(**meta,**fit.loc['test'].to_dict()))
                w=pd.DataFrame(dict(gal=raw_fields['data'],random=ratio*raw_fields['random']))
                w['diff']=w.gal-w.random
                fit=d.evaluate(w)
                for i,name in enumerate(w):
                    fraw.append(dict(sample=key,anchor=base,guard=guard,term=name,mean=w[name].mean(),
                                 contrast=fit.mean[i],se=fit.se[i],t=fit.mean[i]/fit.se[i]))
    for tag,x in [('guard',rows),('guard_margin',pairs),('guard_counts',fraw)]:
        pd.DataFrame(x).to_csv(OUT/f'conditional_{tag}.csv',index=False,float_format='%.12g')
    print(pd.DataFrame(rows).query('guard==0')[['sample','anchor','source','norm','norm_se','t']].round(5)
          .to_string(index=False))


if __name__=='__main__':
    run()
