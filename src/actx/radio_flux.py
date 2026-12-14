"""Z49. Spatially conditional radio-component comparisons and uncertainty propagation."""
import numpy as np
import pandas as pd
from . import radio_flux_data as g

a,s,rp=g.a,g.s,g.rp
NAMES=['act','radio','delta']
BINS=[-np.inf,5.,10.,15.,20.,30.,50.,100.,200.,500.,np.inf]


def strata(t,key):
    pos=np.digitize(t.err.values,[2.,4.,6.,10.])
    distance=np.digitize(t.rad.values,[10.,15.,20.,30.])
    shape=t.compact.values.astype(int)
    if key=='size':
        return shape
    if key=='precision':
        return pos
    if key=='tangent':
        return np.digitize(t.err_alt.values,[2.,4.,6.,10.])
    if key=='distance':
        return distance
    if key=='both':
        return pos*2+shape
    if key=='all':
        return (pos*2+shape)*5+distance
    return np.zeros(len(t),int)


def estimate(out,tag,t,case,width=6.,offset=0.,pivot=20.,cut=40.):
    use=t.rad.values<=cut
    if case=='on':
        use&=t.slot.values==0
    if case=='unique':
        idx=t.field.values*9+t.slot.values
        use&=np.bincount(idx[use],minlength=int(idx.max()+1))[idx]==1
    if case=='compact':
        use&=t.compact.values
    if case=='extended':
        use&=~t.compact.values
    if case=='good':
        use&=t.err.values<=4.
    if case=='separated':
        # Every source appears in only one aperture at this radius.
        jj=t.source.values
        use&=np.bincount(jj[use],minlength=jj.max()+1)[jj]==1
    if case=='west':
        use&=t.lon.values>=180.
    if case=='east':
        use&=t.lon.values<180.
    d=t[use]
    sky=a.sky_blocks(d.ra.values,d.dec.values,width,offset)
    faint=d.flux.values<pivot
    wt=d.sgn.values
    marks=d[NAMES].values
    cells,by,gross,same,n=g.products(sky,strata(d,case),d.field.values,faint,wt,marks)
    net=by[:,0]
    base=dict(tag=tag,case=case,width=width,offset=offset,pivot=pivot,cut=cut,
          fields=d.field.nunique(),entries=len(d),sources=d.source.nunique(),blocks=len(cells),strata=n,
          faint_net=wt[faint].sum(),bright_net=wt[~faint].sum(),gross=gross,same=same,
          denominator=net.sum(),min_delete=net.sum()-net.max(),negative=(net<0.).sum(),
          effective=net.sum()**2/max(1.,net@net),peak=net.max()/net.sum() if net.sum()>0 else np.nan)
    if base['min_delete']<=0. or base['denominator']<=0.:
        out['flux_design'].append(dict(**base,valid=0))
        return
    out['flux_design'].append(dict(**base,valid=1))
    v=g.summarize(by)
    err=s.lm.jack(v)
    np.testing.assert_allclose(v[:,:,0]-v[:,:,1],v[:,:,2],atol=1.e-11)
    x,y=np.split(by[:,1:],2,axis=1)
    change=x-y
    if case=='main':
        for j,cell in enumerate(cells):
            out['flux_blocks'].append(dict(tag=tag,block=cell,weight=net[j],
                             **dict(zip(NAMES,change[j]))))
    for j,name in enumerate(NAMES):
        row=dict(**base,mark=name,faint=v[0,0,j],bright=v[0,1,j],diff=v[0,2,j],se=err[2,j],
             signed=change[:,j].sum(),low=v[1:,2,j].min(),high=v[1:,2,j].max())
        out['flux'].append(row)
        if case=='main':
            delta=change[:,j]
            draws=s.distribution(net,delta,195197)
            if len(draws)<9800:
                raise ArithmeticError('bootstrap')
            lo,hi=np.percentile(draws,[2.5,97.5])
            prob=s.st.sign(delta[:,None]/np.linalg.norm(delta),n=99999)[0]
            out['flux_test'].append(dict(**row,lo95=lo,hi95=hi,draws=9999,valid=len(draws),p=prob,signs=99999))


def profile(out,tag,t):
    ok=t.rad.values<=40.
    for i,(lo,hi) in enumerate(zip(BINS,BINS[1:])):
        use=ok&(t.flux.values>=lo)&(t.flux.values<hi)
        if not use.any():
            continue
        z=t[use]
        w=z.sgn.values
        sky=a.sky_blocks(z.ra.values,z.dec.values)
        b,by=a.grouped(sky,w[:,None]*np.column_stack([np.ones(len(z)),z[NAMES].values,z.compact.values]))
        n=by[:,0]
        base=dict(tag=tag,bin=i,lower=lo,upper=hi,blocks=len(b),on=(w>0).sum(),
                  control=-(w[w<0]).sum(),net=n.sum())
        if n.sum()-n.max()<=0. or len(b)<3:
            out['flux_bins'].append(dict(**base,valid=0))
            continue
        mean,se,_=a.ratio(by[:,1:],n)
        key=NAMES+['compact']
        out['flux_bins'].append(dict(**base,valid=1,**dict(zip(key,mean)),
                                  **dict(zip((k+'_se' for k in key),se))))


def run():
    out={k:[] for k in ['flux','flux_design','flux_test','flux_blocks','flux_bins']}
    for tag in rp.TAGS:
        t=g.pairs(tag)
        profile(out,tag,t)
        for key in ['main','on','unique','separated','size','precision','tangent','distance',
                     'both','all','compact','extended','good','west','east']:
            estimate(out,tag,t,key)
        for w,o in [(1.,0.),(3.,0.),(6.,3.),(12.,0.),(18.,9.)]:
            estimate(out,tag,t,'grid',w,o)
        for pivot in [10.,15.,30.,50.,100.]:
            estimate(out,tag,t,'pivot',pivot=pivot)
        for cut in [25.,60.]:
            estimate(out,tag,t,'aperture',cut=cut)
        for control in [7.,18.]:
            estimate(out,tag,g.pairs(tag,control),'offset'+str(int(control)))
    if len(out['flux_test'])!=6:
        raise ArithmeticError('main family')
    for row,h in zip(out['flux_test'],s.st.holm([e['p'] for e in out['flux_test']])):
        row['holm']=h
    for key,tab in out.items():
        rp.write(key,tab)
    print(pd.DataFrame(out['flux_test'])[['tag','mark','faint','bright','diff','se','lo95','hi95',
                             'denominator','effective','p','holm']].to_string(index=False))


if __name__=='__main__':
    run()
