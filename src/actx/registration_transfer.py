"""Z45c. Transfer fixed western eRASS1 ACT offsets to other portions of the sky."""
import numpy as np
import pandas as pd
from . import registration_stats as s

r,p=s.r,s.r.p
LABELS=np.arange(-60,20,10)
MAIN='main'
PLANS=['half','uniform','bins','column','row']


def read():
    t=pd.read_csv(p.OUT/'astrometry_mode.csv')
    z=t[(t.tracer=='xray_corrected')&(t.area=='west')&(t.threshold==0.)&(t.sigma==14.)]
    t0=z.set_index('group')
    columns=['ra_west','dec_north']
    fixed=t0.loc[MAIN,columns].values.astype(float)
    bins=t0.loc[['lat'+str(k) for k in LABELS],columns].values.astype(float)
    if not np.isfinite(bins+fixed[None]).all() or np.max(abs(bins-15.))>5.:
        raise ValueError('preset')
    return fixed,bins


def band(dec):
    return np.floor(dec/10.).astype(int)+6


def apply(t,z,reference):
    """Calculate scores at all models, returning the common support mask."""
    b=band(t.dec.to_numpy())
    ok=(b>=0)&(b<len(LABELS))
    fixed,bins=reference
    x,y=bins[b.clip(0,len(LABELS)-1)].T
    scores=[]
    for pair in [(15.,15.),fixed,(x,y),(x,fixed[1]),(fixed[0],y)]:
        trial=(pair[0]/30.,pair[1]/30.)
        q=r.project(t,z,trial)
        scores.append(r.score(q,len(t)))
    return np.stack(scores,axis=1),b,ok


def summarize(t,values,b,valid,where,name,out,width=6.,offset=0.):
    use=where&valid
    block=s.sky_blocks(t.ra.values[use],t.dec.values[use],width,offset)
    picked,m,x=s.counts(block,values[use])
    total=x.sum(axis=0)/m.sum()
    markers=dict(sample=name,width=width,offset=offset,all_fields=where.sum(),
            used=use.sum(),blocks=len(m),active=np.any(x!=0.,axis=(1,2)).sum())
    if width==6. and offset==0.:
        for j,lat in enumerate(LABELS):
            q=use&(b==j)
            if q.sum()==0:
                continue
            item=values[q,:,0].mean(axis=0)
            out['transfer_bins'].append(dict(sample=name,low=lat,fields=q.sum(),**dict(zip(PLANS,item)),
                        gain=item[2]-item[1]))
    for model,j,refs in [('bins',2,[1,0]),('column',3,[1]),('row',4,[1])]:
        diff=x[:,j,None,:]-x[:,refs,:]
        mean,se,loo=s.summarize(m,diff)
        main=(width==6. and offset==0. and model=='bins')
        if main:
            boot=s.bootstrap(m,diff[:,:,0],9999)
            ps=s.sign(diff[:,:,0],99999)
            ph=s.holm(ps)
        for col,k in enumerate(refs):
            out['transfer'].append(dict(**markers,model=model,ref=PLANS[k],
                score=total[j,0],gain=mean[col,0],se=se[col,0],control=mean[col,2],control_se=se[col,2],
                loo_min=loo[:,col,0].min(),loo_max=loo[:,col,0].max()))
            if main:
                l,u=np.percentile(boot[:,col],[2.5,97.5])
                out['transfer_test'].append(dict(sample=name,model=model,ref=PLANS[k],
                    gain=mean[col,0],se=se[col,0],low=l,high=u,signs=99999,p=ps[col],holm=ph[col]))


def run():
    reference=read()
    out={k:[] for k in ['transfer','transfer_bins','transfer_test']}
    for key in ['lrg','elg','xray']:
        if key=='xray':
            t,_=p.sample()
            z=p.data(t)
            cases=[('I',((t['mask']=='I')&(t.group=='single')).values),
                   ('training',((t['mask']=='S')&t.group.isin(p.c.AXES)).values)]
        else:
            t=r.optical_targets()
            z=r.data(t,key)
            main=t.group.isin(p.c.AXES).values
            cases=[(key+'_east',main&~t.west.values),(key+'_west',main&t.west.values)]
        values,b,ok=apply(t,z,reference)
        for name,where in cases:
            for w,o in [(6.,0.),(6.,3.),(12.,0.),(18.,9.)]:
                summarize(t,values,b,ok,where,name,out,w,o)
    for k,v in out.items():
        p.write(k,pd.DataFrame(v))
    print(pd.DataFrame(out['transfer_test']).to_string(index=False))


if __name__=='__main__':
    run()
