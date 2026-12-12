"""M2. Fixed-scale pair geometry and a discontinuity at an optical aperture."""
import numpy as np
import pandas as pd
from .aperture_pairs import E,read
from .neighbor_stats import common,weights,SIGNS,GROUPS,summary,inside
from .measure import sky_blocks
from .surroundings import wh_table
from .inference import holm
from .fetch import ROOT

MID=(5000.,11000.)
FAR=(24000.,36000.)


def spec_frame(p,w):
    both=w.spec.values[p.j.values]==1
    p=p[both].reset_index(drop=True)
    idx=p[['i','j']].values
    i,j=idx.ravel(),idx[:,::-1].ravel()
    a=pd.DataFrame(dict(i=i,j=j))
    for name in ['z','mass','dec','r500','Ngal']:
        a[name]=w[name].values[i]
        a['other_'+name]=w[name].values[j]
    for name in ['distance','ra','dv']:
        a[name]=np.repeat(p[name].values,2)
    a['dv']*=np.tile([1.,-1.],len(p))
    a['lat']=np.repeat(p.dec.values,2)
    a['logR']=np.log10(a.r500)
    a['logM']=np.log10(a.mass)
    a['logN']=np.log10(a.Ngal)
    a['residual']=a.logR-a.logM/3.+(2./3.)*np.log10(E(a.z))
    a['other_logR']=np.log10(a.other_r500)
    a['Q']=a.distance/np.maximum(a.r500,a.other_r500)
    a['V']=abs(a.z-a.other_z)/(.04*(1.+(a.z+a.other_z)*.5))
    return a


def marks(a,region,tag='primary',limit=.70,heavy=1.25,lower=1.07,upper=1.60,side=(2.3,3.1),
          mass_range=(0.,2.),q_min=0.,width=6.,offset=0.,**opts):
    use=(np.maximum(a.mass,a.other_mass)<=heavy)&(np.minimum(a.mass,a.other_mass)>=.47)
    use&=(np.maximum(a.r500,a.other_r500)<=limit)&inside(a.mass,mass_range)
    use&=a.Q>=q_min
    if region=='external':
        use&=((a.dec>25.5)&(a.other_dec>25.5))|((a.dec< -64.5)&(a.other_dec< -64.5))
    elif region=='strip':
        use&=a.dec.between(-64.,25.)&a.other_dec.between(-64.,25.)
    else:
        assert region=='full'
    k,g,s,n=common(a,compact=(lower,upper),wide=side,variable='distance',extra_mass=(.58,),use=use,**opts)
    b=sky_blocks(a.ra.values[k],a.lat.values[k],width,offset)
    cells=np.unique(b)
    W=weights(s,g,b,cells)
    cols=['logR','residual','logN','z','mass','other_z','other_mass','distance','logM','other_logR','Q']
    X=a[cols].values[k]
    vals=W@(SIGNS[g,None]*X)
    out=[]
    meta=dict(region=region,variant=tag,blocks=len(cells),raw=n.sum(),n=len(k),n_target=len(np.unique(a.i.values[k])),
              strata=s.max()+1,min_q=a.Q.values[k].min())
    for j,name in enumerate(cols):
        m=[W[0,g==u]@X[g==u,j] for u in range(4)]
        np.testing.assert_allclose(vals[0,j],SIGNS@m,atol=1.e-11)
        out.append(dict(**meta,mark=name,**dict(zip(GROUPS,m)),**summary(vals[:,j],len(cells)-1)))
    return pd.DataFrame(out)


def mark_suite(a):
    results=[]
    cases=[('primary',{}),('disjoint',dict(unique=True)),('smaller',dict(limit=.63)),
           ('low',dict(mass_range=(0.,.7))),('high',dict(mass_range=(.7,2.))),
           ('placebo',dict(mid=FAR,far=(36000.,48000.))),('wide_cells',dict(width=12.)),
           ('shifted',dict(offset=3.)),('q_min',dict(q_min=1.65)),
           ('angle_inner',dict(lower=1.07,upper=1.30)),('angle_outer',dict(lower=1.30,upper=1.60)),
           ('larger',dict(lower=1.60,upper=2.0)),('physical',dict(mid=(0.,1500.))),
           ('transition',dict(mid=(1500.,5000.))),('edge',dict(mid=(11000.,18000.))),
           ('beyond',dict(mid=(18000.,24000.)))]
    for region in ['external','strip','full']:
        for tag,opt in cases:
            results.append(marks(a,region,tag,**opt))
    return pd.concat(results,ignore_index=True)


def bin_counts(x,dv,block,mark,cut,bins,mid,far):
    """Delete-one counts and mark sums. Index 0 of the replicate axis is the full sky."""
    lower=cut-bins*.01
    inner=inside(abs(dv),mid)
    outer=inside(abs(dv),far)
    take=(inner|outer)&(x>=lower)&(x<cut+bins*.01)
    j=np.floor((x[take]-lower)*100).astype(int).clip(0,2*bins-1)
    cells,k=np.unique(block[take],return_inverse=True)
    h=np.zeros((len(cells)+1,2,2*bins,2))
    np.add.at(h,(k.ravel()+1,outer[take].astype(int),j),np.column_stack([np.ones(len(j)),mark[take]]))
    return lower+.01*(np.arange(2*bins)+.5),h.sum(axis=0)-h


def limits(r,h,cut):
    """Separate local linear fits, evaluated at cut with unit bin weights."""
    out=[]
    for use in (r<cut,r>=cut):
        x=r[use]-cut
        coeff=np.linalg.pinv(np.column_stack([np.ones(len(x)),x]))[0]
        out.append(np.einsum('ijkm,k->ijm',h[:,:,use],coeff/r[use]))
    # groups are compact middle, compact far, outer middle, outer far
    return np.concatenate(out,axis=1)


def window(p,w,typ,tag,cut=1.,bins=12,mid=MID,far=FAR,width=6.,offset=0.):
    i,j=p.i.values,p.j.values
    both=w.spec.values[j]==1
    if typ=='spec_photo':
        target=i[~both]
        x=p.x.values[~both]
        k=np.flatnonzero(~both)
    elif typ=='photo_spec':
        target=j[~both]
        x=p.other_x.values[~both]
        k=np.flatnonzero(~both)
    elif typ=='spec_spec':
        k=np.repeat(np.flatnonzero(both),2)
        target=np.column_stack([i[both],j[both]]).ravel()
        x=np.column_stack([p.x.values[both],p.other_x.values[both]]).ravel()
    else:
        raise ValueError(typ)
    blocks=sky_blocks(p.ra.values[k],p.dec.values[k],width,offset)
    z=w.z.values[target]
    mark=np.log10(w.r500.values[target]/w.mass.values[target]**(1./3.)*E(z)**(2./3.))
    r,h=bin_counts(x,p.dv.values[k],blocks,mark,cut,bins,mid,far)
    side=limits(r,h,cut)
    n=len(h)-1
    meta=dict(sample=typ,variant=tag,cut=cut,bins=bins,mid0=mid[0],mid1=mid[1],blocks=n,n=h[0,...,0].sum())
    area=side[:,:,0]
    valid=(area>0).all()
    rows=[]
    for key in ['log_count','radius_residual']:
        row=dict(**meta,mark=key,valid=valid)
        if valid:
            vals=np.log(area) if key=='log_count' else side[:,:,1]/area
            row.update(**dict(zip(GROUPS,vals[0])),**summary(vals@SIGNS,n-1))
        rows.append(row)
    data=pd.DataFrame(dict(x=r,left=r<cut,middle=h[0,0,:,0],far=h[0,1,:,0],
                           middle_mark=h[0,0,:,1],far_mark=h[0,1,:,1])).assign(sample=typ,variant=tag)
    return rows,data


def window_suite(p,w):
    cases=[('primary',{}),('narrow',dict(bins=8)),('wide',dict(bins=18)),
           ('farther',dict(far=(36000.,48000.))),('placebo',dict(mid=FAR,far=(36000.,48000.))),
           ('shifted',dict(offset=3.)),('wide_cells',dict(width=12.)),
           ('physical',dict(mid=(0.,1500.))),('transition',dict(mid=(1500.,5000.))),
           ('edge',dict(mid=(11000.,18000.))),('beyond',dict(mid=(18000.,24000.))),
           ('small',dict(cut=.8)),('large',dict(cut=1.24)),('larger',dict(cut=1.4))]
    rows=[]
    distributions=[]
    for target in ['spec_photo','photo_spec','spec_spec']:
        for tag,opt in cases:
            fit,data=window(p,w,target,tag,**opt)
            rows.extend(fit)
            distributions.append(data)
    return pd.DataFrame(rows),pd.concat(distributions,ignore_index=True)


def main():
    w=wh_table()
    p=read(w)
    df=mark_suite(spec_frame(p,w))
    jump,hist=window_suite(p,w)
    ma=(df.region=='external')&(df.variant=='primary')&(df.mark=='logR')
    mb=(jump['sample']=='spec_photo')&(jump.variant=='primary')&(jump.mark=='log_count')
    pv=np.r_[df.p.values[ma],jump.p.values[mb]]
    adjust=holm(np.where(np.isfinite(pv),pv,1.))
    df.loc[ma,'holm_2']=adjust[0]
    jump.loc[mb,'holm_2']=adjust[1]
    for name,t in [('marks',df),('edge',jump),('hist',hist)]:
        t.to_csv(ROOT/f'results/radius_{name}.csv',index=False,float_format='%.11g')
    print(df[(df.variant=='primary')&df.mark.isin(['logR','residual'])].round(7).to_string(index=False))
    print(jump[jump.variant=='primary'].round(7).to_string(index=False))


if __name__=='__main__':
    main()
