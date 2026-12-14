"""Z106. Absolute same- and different-tile alignments, angle swaps and synthetic skies."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import racs_tile_axes as a,racs_at20_sample as m

d=a.d
SEED=2147659


def verify(w,p,obj,weight,expected):
    """Compare with a group-by of the original directed pairs, including unsupported cells."""
    k=np.round((p.sep-.2)*10.,9).astype(int)
    z=w.tile.values
    y=p.relative(np.exp(2.j*np.deg2rad(w.pa.values))).real
    tab=pd.DataFrame(dict(origin=p.i,neighbor=p.j,ring=k,same=z[p.i]==z[p.j],y=y))
    out=[]
    for j,(tag,mask) in enumerate([('all',np.ones(len(w),bool)),
             ('tile',z!=np.argmax(np.bincount(z))),('region',w.ra.values>=24.)]):
        wt,n,ncell=obj.weights(mask)
        h=tab[mask[p.i]&mask[p.j]]
        grouped=h.groupby(['origin','ring','same']).y.mean().unstack().dropna()
        v=(grouped[True]-grouped[False]).groupby('origin').mean()
        if ncell!=len(grouped) or n!=len(v):
            raise ValueError('direct reference support')
        point=wt@expected
        np.testing.assert_allclose(point,v.mean(),atol=1.e-12)
        if j==0:
            np.testing.assert_array_equal(wt,weight)
        out.append(dict(case=tag,n=n,cells=ncell,direct=v.mean(),value=point,error=abs(point-v.mean())))
    return out


def parts(w,obj,wt,y):
    def by_arm(weight):
        return np.stack([weight.clip(min=0.)@y,(-weight).clip(min=0.)@y,weight@y])
    value=by_arm(wt)
    records=[]
    for kind,width,phase,region in a.blocks(w):
        ids=np.unique(np.r_[region[obj.first],region[obj.second]])
        samples=np.stack([by_arm(obj.weights(region!=k)[0]) for k in ids])
        se=samples.std(axis=0)*np.sqrt(len(ids)-1)
        half=t.isf(.025,len(ids)-1)*se
        for j,key in enumerate(a.CHECKS[:y.shape[1]]):
            for i,label in enumerate(['same','different','contrast']):
                v=value[i,j]
                records.append(dict(kind=kind,width=width,phase=phase,term=key,group=label,
                   regions=len(ids),value=v,se=se[i,j],low=v-half[i,j],high=v+half[i,j]))
    return records


def scramble(rng,n,index):
    order=np.argsort(index,kind='stable')
    draw=np.argsort(index+rng.random((n,len(index))),axis=1)
    return draw[:,np.argsort(order)]


def rotate(w,q,wt,mode,seed,reps=1999):
    rng=np.random.default_rng(seed)
    unit=np.exp(2.j*np.deg2rad(w.pa.values))
    vec=q.frame()
    score=q.relative(unit)
    group=w.tile.values
    if mode in ['one','three']:
        scale=1 if mode=='one' else 3
        arr=np.column_stack([np.floor(w.ra/scale),np.floor(w.dec/scale)])
        group=np.unique(arr,axis=0,return_inverse=True)[1]
    if mode=='permutation':
        group=np.zeros(len(w),int)
    _,code,cnt=np.unique(group,return_inverse=True,return_counts=True)
    hot=np.stack([wt.clip(min=0.),(-wt).clip(min=0.),wt])
    results=[]
    for j in range(0,reps,40):
        n=min(40,reps-j)
        if mode=='uniform':
            v=np.exp(2.j*np.pi*rng.random((n,len(unit))))
        elif mode=='synthetic':
            center=np.exp(2.j*np.pi*rng.random((n,len(cnt))))
            v=center[:,code]*np.exp(2.j*rng.normal(scale=.5,size=(n,len(unit))))
        else:
            order=scramble(rng,n,code)
            if not j:
                np.testing.assert_array_equal(code[order],np.broadcast_to(code,order.shape))
            v=unit[order]
        y=vec*v[:,q.i].conj()*v[:,q.j]
        results.append(y@hot.T)
    draws=np.vstack(results)
    out=[]
    for i,arm in enumerate(['same','different','contrast']):
        truth=np.exp(-1.)*((wt.clip(min=0.)@vec).real) if i!=1 else 0.
        for key,v,rule in [('alignment',draws[:,i].real,np.real),('handed',draws[:,i].imag,np.imag)]:
            point=rule(score@hot[i])
            low,high=np.quantile(v,[.025,.975])
            row=dict(mode=mode,term=key,arm=arm,n=len(unit),reps=reps,seed=seed,value=point,
                 mean=v.mean(),sd=v.std(ddof=1),low=low,high=high,blocks=len(cnt),singles=(cnt==1).sum(),
                 fraction_ge=(1+(v>=point).sum())/(1+reps))
            if mode in ['uniform','synthetic'] and key=='alignment':
                row['truth']=0. if mode=='uniform' else truth
                if abs(row['truth']-row['mean'])>6.*row['sd']/np.sqrt(reps):
                    raise ValueError('synthetic recovery')
            out.append(row)
    return out


def bins(z):
    out=[]
    for sample in d.SETS:
        w=d.select(z,sample)
        p=d.pairs(w)
        for width in [.05,.10,.20]:
            x=(p.sep-.2)/width
            out.append(dict(sample=sample,n=len(x),width=width,changed=int(
                     (np.floor(x)!=np.floor(np.round(x,9))).sum()),
                     min_margin_arcsec=3600.*width*abs(x-np.rint(x)).min()))
    return out


def run():
    z=d.population()
    w=d.select(z,'main')
    p=d.pairs(w).directed()
    design,q=a.arrange(w,p)
    wt,n,c=design.weights()
    y=a.measurement(w,q)
    checks=verify(w,p,design,wt,y[:,0])
    d.write('controls_audit',checks)
    d.write('controls_edges',bins(z))
    rows=parts(w,design,wt,y[:,:4].copy())
    d.write('controls_arms',rows)
    h=m.collect()[0]
    table=z.set_index('id',drop=False)
    bright=table.loc[h.r1].reset_index(drop=True)
    np.testing.assert_allclose(bright.flux,h.flux)
    if set(w.id)&set(bright.id):
        raise ValueError('faint sample overlap')
    out={k:[] for k in ['main','support','grid','delete']}
    for name,v in [('low2',bright),('low2_flag0',bright[h.resolved==0]),('low2_flag1',bright[h.resolved==1])]:
        v=v.reset_index(drop=True)
        a.analyze(out,v,d.pairs(v).directed(),name)
    d.write('controls_low2',out['main'])
    d.write('controls_low2_support',out['support'])
    null=[]
    for j,mode in enumerate(['uniform','synthetic','permutation','three','one','tile']):
        sample=rotate(w,q,wt,mode,SEED+j)
        print(mode,[(round(r['mean'],4),round(r['sd'],4)) for r in sample if r['term']=='alignment'],flush=True)
        null.extend(sample)
    d.write('controls_random',null)


if __name__=='__main__':
    run()
