"""S1. Spectroscopic composition of the jump, conditional on center spectroscopy."""
import numpy as np
import pandas as pd
from .pivotal_pairs import inputs
from .pivotal import weights,analyze,result,intercepts
from .pivotal_analysis import fraction,selections,OUT,diff,PATH

BINS=np.array([0.,.001,.002,.003,.004,.005,.0075,.01,.015,.02,.025,.03,.035,.04,
               .045,.05,.06,.07,.08,.10,.12,.15,.20,.30,.50,1.])


def spectral_counts(p,ref,variant='data',h=.2):
    """Compressed (target, absolute redshift, sign) counts of inside minus outside."""
    from .radial_filter import kernel
    i=p['i']
    w=weights(p,variant)
    y=p['x']-1.
    q=(abs(y)<h)&np.isfinite(ref[i])&(w!=0.)
    u=(p['z'][q]-ref[i[q]])/(1.+ref[i[q]])
    d=np.searchsorted(BINS,abs(u),side='right')-1
    val=w[q]*kernel(abs(y[q]),h)*np.where(y[q]<=0.,1.,-1.)
    m=len(BINS)-1
    assert d.min()>=0 and d.max()<m
    ix=2*(m*i[q].astype(np.int64)+d)+(u>=0)
    return np.bincount(ix,weights=val,minlength=len(ref)*m*2).reshape(len(ref),m,2)


def integrate(q,lo,hi):
    left=np.flatnonzero(BINS==lo).item()
    right=np.flatnonzero(BINS==hi).item()
    return q[:,left:right,:].sum(axis=(1,2))


def histogram(a,q,k,name):
    b=q.reshape(len(q),-1)
    info=analyze(a,b,k)
    p=np.eye(b.shape[1])
    result0=[]
    for j,(low,high) in enumerate(zip(BINS[:-1],BINS[1:])):
        x,y=p[2*j],p[2*j+1]
        for tag,coef in [('front',x),('back',y),('both',x+y),('asymmetry',y-x)]:
            v=result(info,coef)
            result0.append(dict(sample=name,sign=tag,n=info['n'],lo_u=low,hi_u=high,
                                rate=v['estimate']/(high-low),rate_se=v['se']/(high-low),**v))
    return pd.DataFrame(result0)


def fractions(a,q,k,name):
    den=integrate(q,0.,.05)
    output=[]
    for lim in [.005,.01,.015,.02,.025,.03]:
        y=integrate(q,lim,.05)
        r=fraction(a,y,den,k)
        v=analyze(a,y[:,None],k)
        z=result(v,[1.])
        output.append(dict(sample=name,lim=lim,n=k.sum(),blocks=v['blocks'],**r,**z))
    return pd.DataFrame(output)


def main():
    a,p=inputs()
    ref=a.ref.values
    use=selections(a,'separated',6)
    s=a.spec.values==1
    ex=a.match.values
    accurate=ex&(abs(a.z.values-a.zs.values)/(1.+a.zs.values)<.002)
    sub=use&(ref>=.48)&(ref<1.)
    opts=[('base',use),('interior',sub),('known',use&s),('lrg_only',use&~s),
          ('near_exact',use&ex&(a.d1.values<.25)),('both',use&ex&s),('agree',use&accurate),
          ('secure',sub&accurate&(a.d1.values<.25)),('small_z',use&(a.z.values<=.7)),
          ('large_z',use&(a.z.values>.7)),('m1',use&(a.mass.values>=1.)),
          ('m_low',use&(a.mass.values<1.)),('N10',use&(a.Ngal.values>=10)),
          ('i',use&(a.source.values==1)),('no_i',use&(a.source.values==2))]
    hist=[]
    pieces=[]
    for name,r,w,h in [('base',ref,'data',.2),('exact_z',np.where(ex,a.zs,np.nan),'data',.2),
                       ('narrow',ref,'data',.1),('unit',ref,'raw',.2),('deeper',ref,'deep',.2),('net',ref,'net',.2)]:
        q=spectral_counts(p,r,w,h)
        if name=='base':
            with np.load(PATH) as z:
                np.testing.assert_equal(z['ids'],a.id.values)
                np.testing.assert_allclose(integrate(q,.01,.05),diff(z['separated']),atol=1.e-11)
                np.testing.assert_allclose(integrate(q,0.,.05),diff(z['precise']),atol=1.e-11)
        for tag,k in (opts if name=='base' else [(name,use&np.isfinite(r))]):
            pieces.append(fractions(a,q,k,tag))
            if tag in ['base','known','lrg_only','agree','exact_z','interior','N10']:
                hist.append(histogram(a,q,k,tag))
    counts=pd.concat(hist,ignore_index=True)
    counts.to_csv(OUT/'pivotal_spectra.csv',index=False,float_format='%.12g')
    ratios=pd.concat(pieces,ignore_index=True)
    ratios.to_csv(OUT/'pivotal_separations.csv',index=False,float_format='%.12g')
    print(ratios[(ratios.lim==.01)|(ratios['sample']=='base')][
        ['sample','lim','n','estimate','se','t','ratio','ratio_lo','ratio_hi']].round(5).to_string(index=False))


if __name__=='__main__':
    main()
