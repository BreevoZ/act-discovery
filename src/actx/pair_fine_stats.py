"""Z32b. Angularly varying regression and its sensitivity to sky and band choices."""
from dataclasses import dataclass
import numpy as np
from . import pair_fine_cal as c,pair_spectrum as s,pair_angle as ang
from .inference import group_sum
from .compact import signature

a,f=c.a,c.f
T=s.T
NB=f.NB
FIELDS={k:s.VECTORS[k] for k in ['delta','y4','cib4','cib_change','B_minus_T','triple','T']}
M=np.r_[f.MID,4250.]
CUTS=dict(common=.5+.5*np.cos(np.pi*np.clip((M-3000.)/1000.,0.,1.)),all=np.ones_like(M),
          sharp=M<4000.,inner=(M>=500.)&(M<3500.))
for name,(lo,hi) in s.RANGES.items():
    if name!='all':
        CUTS[name]=(M>=lo)&(M<hi)
MODELS={'primary':('footprint',20.,1),'wide':('footprint',60.,1),
        'mask':('mask',20.,1),'gradient':('gradient',20.,1),
        'coarse':('footprint',20.,10)}
FILES=['charts','gain','total','regions','support']


@dataclass
class Transfer:
    power: np.ndarray
    window: np.ndarray
    weights: np.ndarray
    distance: np.ndarray
    cal: dict


def regression(blocks,z,cal,exclude,width=1):
    ra=(180.-(cal['x']+(c.N-1)*.5)/120.)%360.
    bc=np.array([s.old.center(b)[0] for b in blocks])
    dist=abs((bc[:,None]-ra+180.)%360.-180.)
    w=cal['weight']*(dist>=exclude)
    if w.sum(axis=1).min()<=0.:
        raise ArithmeticError('no off-site spectra')
    w/=w.sum(axis=1,keepdims=True)
    n=len(cal['weight'])
    # Combine consecutive bands before dividing by the number of modes.
    combined=cal['power'].reshape(n,NB//width,width,5,5).sum(axis=2)
    population=cal['pop'].reshape(n,NB//width,width).sum(axis=2)
    p=combined*(np.cos(np.deg2rad(cal['dec']))[:,None]/population)[:,:,None,None]
    local=(w@p.reshape(n,-1)).reshape(len(blocks),-1,5,5)
    local/=np.cos(np.deg2rad(z['dec']))[:,None,None,None]
    model=np.repeat(local,width,axis=1)
    return Transfer(model,z['window'][:,:,:NB],w,dist,cal)


def support(name,r):
    w=r.weights
    return dict(model=name,charts=w.shape[1],minimum=(w>0).sum(axis=1).min(),
                maximum=(w>0).sum(axis=1).max(),max_weight=w.max(),
                closest=r.distance[w>0].min(),min_modes=r.cal['pop'].min()*c.N**2,
                stamp=signature(*r.cal.values()))


def chart_rows(cal):
    for j in range(len(cal['x'])):
        row=dict(x=cal['x'][j],y=cal['y'][j],latitude=cal['dec'][j])
        for k,key in enumerate(c.METHODS):
            row[key]=cal['weight'][j,k]/c.N**2
        yield row


def gains(r,ref,z,j,model):
    ok=ref.use[:,j]
    meta=dict(model=model,case=ref.cases[j])
    u=r.power[ok]
    w=r.window[ok,j]
    pred=np.einsum('gm,gmij->mij',w,u)
    terms=z['terms'][ok,1,j]
    delta=s.VECTORS['delta']
    gy=s.gain(u,delta)
    temp=np.einsum('gfm,f->gm',terms,T)
    raw=np.einsum('gfm,f->gm',terms,delta)
    clean=raw[:,:NB]-gy*temp[:,:NB]
    est=s.gain(pred,delta)
    y=s.project(pred,delta,delta)
    tt=s.project(pred,T,T)
    mean,se=ang.estimate(clean,ref.size[ok,j])
    for k,l in enumerate(f.MID):
        yield dict(**meta,ell=l,gain=est[k],sd_T=np.sqrt(tt[k]),sd_delta=np.sqrt(y[k]),
                 weight=w[:,k].sum(),T=temp[:,k].sum(),delta=raw[:,k].sum(),
                 residual=mean[k],se=se[k])


def contract(terms,vec,coeff):
    target=np.einsum('gfm,f->gm',terms,vec)
    temp=np.einsum('gfm,f->gm',terms,T)
    res=target.copy()
    res[:,:NB]-=temp[:,:NB]*coeff
    return target,temp,res


def regional(data,mass,blocks,merges):
    value=data.sum(axis=0)
    delta=data-np.outer(mass/mass.sum(),value)
    np.testing.assert_allclose(delta.sum(axis=0),0.,atol=2.e-11)
    for width,offset in merges:
        v=group_sum(delta,s.geo.merge_blocks(blocks,width,offset))
        err=s.grouped(v)
        yield dict(width=width,offset=offset,groups=len(v),raw=value[0],raw_se=err[0],
                t=value[1],t_se=err[1],value=value[2],se=err[2],removed=value[0]-value[2],
                max_share=abs(v[:,2]).max()/err[2] if err[2]>1.e-15 else 0.)


def test(r,ref,z,j,name):
    ok=ref.use[:,j]
    blocks=ref.blocks[ok]
    mass=ref.size[ok,j]
    p=r.power[ok]
    h=r.window[ok,j]
    for field,vec in FIELDS.items():
        if name!='primary' and field not in ['delta','y4']:
            continue
        coef=s.gain(p,vec) if field!='T' else np.zeros_like(h)
        yy=s.project(p,vec,vec)
        v=np.sum(h*yy,axis=0)
        u=np.sum(h*(yy-coef*s.project(p,vec,T)),axis=0)
        for k,method in enumerate(f.d.METHODS):
            terms=z['terms'][ok,k,j]
            raw,temp,res=contract(terms,vec,coef)
            np.testing.assert_allclose(raw.sum(axis=1),ref.target[ok,j]@vec,atol=5.e-9)
            for label,win in CUTS.items():
                info=dict(model=name,case=ref.cases[j],field=field,method=method,band=label)
                data=np.column_stack([x@win for x in (raw,temp,res)])
                geo=s.geo.GEO if (field in ['delta','y4'] and label in
                         ['common','inner','sharp','all','0_500']) else s.geo.GEO[:1]
                for ix,row in enumerate(regional(data,mass,blocks,geo)):
                    if not ix:
                        lw=win[:NB]**2
                        yield 'total',dict(**info,**row,power_sd_under4000=np.sqrt(lw@v),
                              res_sd_under4000=np.sqrt(lw@u),full_se=s.grouped(ref.delta[ok,j]@vec))
                    if len(geo)>1:
                        yield 'regions',dict(**info,**row)


def run(ref,z,cal):
    for row in chart_rows(cal):
        yield 'charts',row
    for name,(kind,exclude,width) in MODELS.items():
        p=c.select(cal,kind)
        r=regression(ref.blocks,z,p,exclude,width)
        yield 'support',support(name,r)
        for j,key in enumerate(ref.cases):
            for row in gains(r,ref,z,j,name):
                yield 'gain',row
            yield from test(r,ref,z,j,name)


if __name__=='__main__':
    ref,z=f.collect()
    t=s.save('pair_fine',FILES,run(ref,z,c.collect()))
    print(t['support'].to_string(index=False))
    print(t['total'].query("field=='delta' & case=='low' & method=='fill' & "
                              "(band=='common' or model=='primary')").to_string(index=False))
