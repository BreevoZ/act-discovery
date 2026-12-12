"""S5c. Predict a deficit at scaled positions from a marked jump in the initial aperture."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .initial_pairs import inputs,E
from .initial_analysis import selection,OUT
from .pivotal import analyze,weights,masks,intercepts,result
from .pivotal_analysis import diff
from .measure import sky_blocks,held_out
from .ratios import fieller
from .exclusion import arcmin_mpc
from .geometry import ARCMIN

RINGS=np.array([[1.20,1.35],[1.40,1.70],[1.90,2.10]])
ALT=np.array([[1.25,1.40],[1.45,1.65],[1.75,1.90]])


def volume(l,r):
    return .5*(r-l)*(l+r)


def center(l,r):
    return (r**3-l**3)/(3.*volume(l,r))


def dip(rings=RINGS):
    a,b,c=center(*rings.T)
    return np.array([(c-b)/(c-a),-1.,(b-a)/(c-a)])


def change(a,rings=RINGS):
    """Mean count per x dx from unit jump at q=R/r1=1 and uniform surface change."""
    l,r=rings.T
    al=np.minimum(1.,a[:,None]*l)
    ar=np.minimum(1.,a[:,None]*r)
    return volume(al,ar)/volume(l,r)


def curved(a,theta,rings=RINGS):
    """Exact solid angle inside times the reciprocal solid angle derivative at q=1."""
    l,r=rings.T
    al=np.minimum(1.,a[:,None]*l)
    ar=np.minimum(1.,a[:,None]*r)
    h=theta[:,None]
    return 2.*np.sin(.5*h*(ar+al))*np.sin(.5*h*(ar-al))/(h*np.sin(h)*volume(l,r))


class Sky:
    def __init__(self,a,p):
        self.a=a
        self.first=E(a.z.values)**(-2./3.)
        self.angle=self.first*arcmin_mpc(a.z.values)
        self.ratio=a.r500.values/self.first
        self.q=p['r']/self.first[p['i']]
        self.x=p['r']/a.r500.values[p['i']]
        self.p=p
        self.fields=masks(a,p)
        self.fields['wide']=(abs(p['z']-a.ref.values[p['i']])>=.02*(1.+a.ref.values[p['i']]))&self.fields['separated']
        self.fold=held_out(sky_blocks(a.ra.values,a.dec.values))
        assert self.first.max()*1.2<p['hi']
        assert self.first.min()*.8>p['lo']
        assert a.r500.max()*2.8<p['hi']
        assert a.r500.min()*1.2>=p['lo']

    def pairs(self,key,scheme='data'):
        p=self.p
        w=weights(p,scheme)
        valid=self.fields[key]&(w!=0.)
        return Pairs(self,p['i'][valid],self.q[valid],self.x[valid],w[valid],key)


class Pairs:
    def __init__(self,sky,i,q,x,w,key):
        self.sky=sky
        self.a=sky.a
        self.k=selection(self.a,key)&self.a.selected.values
        self.i=i
        self.w=w
        self.x=x
        self.q=q

    def step(self,h=.1,**kw):
        return intercepts(len(self.a),self.i,self.q,self.w,h=h,**kw)

    def observed(self,rings=RINGS):
        v=[]
        for l,r in rings:
            ok=(self.x>=l)&(self.x<r)
            y=np.bincount(self.i[ok],weights=self.w[ok],minlength=len(self.a))
            v.append(y/volume(l,r))
        return np.column_stack(v)

    def measure(self,rings=RINGS,h=.1,**kw):
        # Contribution has support a < 1/l. Require the training window at q=1 to lie above a there.
        assert (1.-h)*rings.min()>1.
        v=self.observed(rings)
        j=diff(self.step(h,**kw))
        prediction=j[:,None]*change(self.sky.ratio,rings)
        return np.column_stack([v@dip(rings),prediction@dip(rings)])


def summary(v):
    o=result(v,[1.,0.])
    p=result(v,[0.,1.])
    r=result(v,[1.,-1.])
    C=v['cov'][::-1,::-1]
    y,x=p['estimate'],o['estimate']
    kind,l,h=fieller(y,x,C,v['blocks'])
    return dict(n=v['n'],blocks=v['blocks'],observed=x,observed_se=o['se'],t=o['t'],
                observed_max=o['max_frac'],predicted=y,predicted_se=p['se'],predicted_t=p['t'],
                predicted_max=p['max_frac'],corr=C[0,1]/(o['se']*p['se']),unexplained=x-y,
                residual_se=r['se'],residual_t=r['t'],residual_p=r['p'],ratio=y/x if x else np.nan,
                ratio_set=kind,ratio_lo=l,ratio_hi=h)


def across(first,second):
    """Difference of estimated amplitudes from disjoint sky, with independent-cell approximation."""
    assert not len(np.intersect1d(first['cell'],second['cell']))
    d=second['avg'][0]
    pred=first['avg'][1]
    a=first['cov'][1,1]
    b=second['cov'][0,0]
    s=np.sqrt(a+b)
    df=(a+b)**2/(a*a/(first['blocks']-1)+b*b/(second['blocks']-1))
    r=d-pred
    delta=t.ppf(.975,df)*s
    return dict(train=first['n'],test=second['n'],prediction=pred,train_se=np.sqrt(a),
                measured=d,test_se=np.sqrt(b),difference=r,se=s,lo=r-delta,hi=r+delta,t=r/s,df=df)


def measurements(sky):
    a=sky.a
    folds=[]
    checks=[]
    for key in ['separated','wide','primary','tight','remote','front','back','adjacent']:
        for scheme in ['data','raw','random','net','deep'] if key in ['separated','wide','remote'] else ['data']:
            v=sky.pairs(key,scheme)
            trial=v.measure()
            def record(label,obs=trial,mask=None,**kw):
                sub=v.k if mask is None else v.k&np.asarray(mask)
                r=analyze(a,obs,sub,**kw)
                checks.append(dict(window=key,scheme=scheme,variant=label,**summary(r)))
                return r
            record('base')
            u=record('fold0',mask=~sky.fold)
            q=record('fold1',mask=sky.fold)
            for j,(s,z) in enumerate([(u,q),(q,u)]):
                folds.append(dict(window=key,scheme=scheme,train_fold=j,**across(s,z)))
            if key not in ('separated','wide') or scheme not in ('data','net'):
                continue
            record('wide_grid',width=12.)
            record('shift',offset=3.)
            record('small_h',v.measure(h=.05))
            record('large_h',v.measure(h=.15))
            record('quadratic',v.measure(order=2))
            record('donut',v.measure(donut=.005))
            record('other_rings',v.measure(rings=ALT))
            for tag,mask in [('published',sky.ratio<=.80),('a_lt.62',sky.ratio<.62),
                             ('a_mid',(sky.ratio>=.62)&(sky.ratio<.75)),('a_high',sky.ratio>=.75),
                             ('low_z',a.z<=.7),('high_z',a.z>.7),('spec',a.spec==1),
                             ('photo',a.spec==0),('north',a.dec>=20.),('south',a.dec<20.),
                             ('small',sky.angle*sky.ratio<1.15),('large',sky.angle*sky.ratio>=1.15),
                             ('i',a.source==1),('no_i',a.source==2),('strict',(a.guard8>=.8)&(a.guard30>=.85))]:
                record(tag,mask=mask)
    return pd.DataFrame(checks),pd.DataFrame(folds)


if __name__=='__main__':
    sky=Sky(*inputs())
    print('bounds',sky.a.r500.min(),sky.a.r500.max(),'max geometry error',np.max(abs(
          curved(sky.ratio,sky.angle*ARCMIN)-change(sky.ratio))),flush=True)
    df,c=measurements(sky)
    df.to_csv(OUT/'redistribution_checks.csv',index=False,float_format='%.12g')
    c.to_csv(OUT/'redistribution_folds.csv',index=False,float_format='%.12g')
    print(df[(df.variant=='base')][['window','scheme','n','observed','observed_se','predicted','predicted_se',
          'unexplained','residual_se','ratio','ratio_lo','ratio_hi']].round(5).to_string(index=False))
    print(c[c.window=='separated'].round(5).to_string(index=False))
