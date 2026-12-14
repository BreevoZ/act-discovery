"""Z111b. Vary inferred intrinsic orientation holding the image response and flux fixed."""
import numpy as np
import pandas as pd
from . import racs_anisotropy as m

NGRID=1024


def crossing(total_snr,pars):
    """Critical total/peak ratio at fixed integrated flux and map noise."""
    if np.any(total_snr<=0.) or not (pars[0]>0. and pars[1]>=0. and 0.<pars[2]<1.):
        raise ValueError('envelope')
    def difference(q):
        return q-m.e.envelope(total_snr/q,pars)
    lo=np.full_like(total_snr,.01,dtype=float)
    hi=np.full_like(total_snr,100.,dtype=float)
    if not ((difference(lo)<0.).all() and (difference(hi)>0.).all()):
        raise ValueError('unbracketed threshold')
    for _ in range(60):
        mid=(lo+hi)*.5
        left=difference(mid)<0.
        lo=np.where(left,mid,lo)
        hi=np.where(left,hi,mid)
    np.testing.assert_allclose(difference(mid),0.,atol=1.e-12)
    return mid


def rotate(q,beam,ratio,cut):
    """Uniform physical angle relative to beam. The phase of q is twice that angle."""
    source=abs(q)
    psf=abs(beam)
    g=1.-source**2-psf**2
    h=2.*source*psf
    ref=1.-abs(q+beam)**2
    if not np.all((g>h)&(ref>0.)):
        raise ValueError('inadmissible convolved fit at some angle')
    norm=ratio/np.sqrt(ref)
    low=norm*np.sqrt(g-h)
    high=norm*np.sqrt(g+h)
    low,high=np.where(h==0.,ratio,low),np.where(h==0.,ratio,high)
    if np.any((low>ratio+1.e-10)|(high<ratio-1.e-10)):
        raise ArithmeticError('orientation bounds')
    c=np.divide(g-(cut/norm)**2,h,out=np.zeros(len(h)),where=h>0.)
    prob=1.-np.arccos(c.clip(-1.,1.))/np.pi
    prob=np.where(low>=cut,1.,np.where(high<=cut,0.,prob))
    if not np.isfinite(prob).all():
        raise ArithmeticError('rotation probability')
    return low,high,prob,norm*np.sqrt(g)


def grid(q,beam,ratio,total_snr,pars,n=NGRID):
    theta=(np.arange(n)+.5)*np.pi/n
    out=np.zeros(len(q))
    for j in range(0,len(q),512):
        k=slice(j,j+512)
        z=abs(q[k,None])*np.exp(1.j*theta)+abs(beam[k,None])
        weight=np.sqrt((1.-abs(z)**2)/(1.-abs(q[k,None]+beam[k,None])**2))
        ratio2=ratio[k,None]*weight
        env=m.e.envelope(total_snr[k,None]/ratio2,pars)
        out[k]=(ratio2>=env).mean(axis=1)
    return out


def calculate(w,verify=False):
    pars,_=m.e.model()
    s=(w.p_flux/w.p_noise).values
    r=w.p_wide.values
    cut=crossing(s,pars)
    np.testing.assert_array_equal(r>=cut,w.margin>=0.)
    q=w.e2.values
    beam=w.beam.values
    lo,hi,pr,quad=rotate(q,beam,r,cut)
    valid=w.trace2.values>=abs(q)
    rg=(w.maj_axis*w.min_axis/(w.p_beam1*w.p_beam2)).values
    trace=(w.maj_axis**2+w.min_axis**2).values
    orthogonal=1.-abs(q+beam)**2
    check=trace*np.sqrt(orthogonal)/(2.*w.p_beam1.values*w.p_beam2.values)
    np.testing.assert_allclose(check,rg,atol=1.e-10)
    meanerr=np.zeros(len(q))
    if verify:
        meanerr=abs(grid(q,beam,r,s,pars)-pr)
        if meanerr.max()>.5/NGRID+1.e-10:
            raise ArithmeticError('angle grid')
    margin=np.log(quad/m.e.envelope(s/quad,pars))
    anychange=(lo<cut)&(hi>cut)
    chance=np.where(r>=cut,1.-pr,pr)
    pcat=np.where(w.resolved.values==1,1.-pr,pr)
    stable=((lo>=cut)&(w.resolved.values==1))|((hi<cut)&(w.resolved.values==0))
    return w.assign(positive=valid,gaussian=rg,closure=np.log(r/rg),critical=cut,
           low=lo,high=hi,prob=pr,delta_pa=chance,anychange=anychange,
           delta_cat=pcat,stable=stable,quad=margin,grid_error=meanerr,
           spread=np.log(hi/lo),shift=margin-w.margin)


def summarize(w):
    out=[]
    for area in ['radio','act','spt']:
        select=np.ones(len(w),bool) if area=='radio' else m.footprint(w,area)[0]
        for meta,g in m.a.strata(w):
            for mask,cond in [('all',select),('positive',select&w.positive.values)]:
                v=w[g&cond]
                if not len(v):
                    continue
                out.append(dict(**meta,area=area,sample=mask,n=len(v),positive=v.positive.sum(),
                   median=v.closure.median(),rms=np.sqrt((v.closure**2).mean()),
                   median_abs=abs(v.closure).median(),p95_abs=abs(v.closure).quantile(.95),
                   max_abs=abs(v.closure).max(),over=(abs(v.closure)>.01).sum(),
                   spread=v.spread.median(),p95=v.spread.quantile(.95),maximum=v.spread.max(),
                   max_error=v.grid_error.max(),ambiguous=v.anychange.sum(),invariant=v.stable.sum(),
                   changed=v.delta_pa.sum(),change_rate=v.delta_pa.mean(),
                   expected_vs_catalog=v.delta_cat.sum(),rotated=(v.quad>=0.).sum(),
                   sign_changes=((v.quad>=0.)!=(v.margin>=0.)).sum()))
    return out


def run():
    w=calculate(m.collect(),True)
    t=pd.DataFrame(summarize(w))
    m.write('rotation',t)
    print('grid discrepancy',w.grid_error.max(),flush=True)
    print(t[(t.area=='act')&(t.structure=='both')][['flag','band','sample','n','median_abs',
         'p95_abs','spread','ambiguous','invariant','changed','change_rate']].round(5).to_string(index=False))


if __name__=='__main__':
    run()
