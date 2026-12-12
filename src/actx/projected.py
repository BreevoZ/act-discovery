"""S4. Differential selected/random amplitudes and relative sharp signal."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .pivotal_pairs import inputs
from .pivotal_analysis import OUT,selections
from .pivotal import analyze,intercepts
from .ratios import fieller
from .exclusion import arcmin_mpc


def subset(p,lo,hi):
    u=(p['x']>=lo)&(p['x']<=hi)
    return {key:v if key in ('totals','n') else v[u] for key,v in p.items()}


def windows(p,ref):
    s=(p['z']-ref[p['i']])/(1.+ref[p['i']])
    u=abs(s)
    m=(u>=.01)&(u<.05)
    return dict(separated=m,wide=(u>=.02)&(u<.05),adjacent=(u>=.005)&(u<.01),tight=u<.005,
                combined=u<.05,front=m&(s<0),back=m&(s>0),wing=(u>=.05)&(u<.08),remote=u>=.08)


def scaled(p,scheme='base'):
    t=p['totals']
    index={'raw':0,'base':1,'deep':3,'no_imaging':4}[scheme]
    weight={'base':p['w'],'raw':np.ones(len(p['w'])),'deep':p['w']*p['high'],
            'no_imaging':p['unweighted_sys']}[scheme]
    return weight*np.where(p['g']==0,1.,t[0,index]/t[1,index])


def edges(p,ref,scheme='base',h=.2):
    samples=windows(p,ref)
    w=scaled(p,scheme)
    d={}
    for name,ok in samples.items():
        z=intercepts(p['n']*2,2*p['i'][ok]+p['g'][ok],p['x'][ok],w[ok],h=h)
        d[name]=z.reshape((-1,4))
    for x in [d['front']+d['back'],d['combined']-d['adjacent']-d['tight']]:
        np.testing.assert_allclose(x,d['separated'],atol=1.e-10)
    return d


def log_contrast(v,c,label):
    """Pointwise delta interval for a positive contrast and geographic delete-one check."""
    c=np.array(c)
    m=v['avg']
    B=v['blocks']
    if (m[c!=0.]<=0.).any():
        return {label:np.nan}
    g=np.divide(c,m,out=np.zeros_like(m),where=c!=0.)
    active=c!=0.
    l=np.log(m[active])@c[active]
    se=np.sqrt(g@v['cov']@g)
    radius=t.ppf(.975,B-1)*se
    loo=m[None,:]-v['n']*v['score']/(v['n']-v['count'])[:,None]
    loo=loo[:,active]
    if (loo>0.).all():
        raw=np.log(loo)@c[active]
        jack=raw.std()*np.sqrt(B-1)
    else:
        jack=np.nan
    return {label:np.exp(l),label+'_lo':np.exp(l-radius),label+'_hi':np.exp(l+radius),
            label+'_log_se':se,label+'_log_jack':jack}


def interval(v,c,d,name):
    mat=np.stack([c,d])
    n,m=mat@v['avg']
    V=mat@v['cov']@mat.T
    kind,left,right=fieller(n,m,V,v['blocks'])
    return {name:n/m if m else np.nan,name+'_lo':left,name+'_hi':right,name+'_set':kind,
            name+'_num':n,name+'_se':np.sqrt(V[0,0]),name+'_den':m}


def stats(v):
    d=v['avg']
    rec=dict(n=v['n'],blocks=v['blocks'],inside=d[0],outside=d[1],rand_in=d[2],rand_out=d[3])
    x=np.eye(len(d))
    i=x[0]-x[2]
    o=x[1]-x[3]
    j=i-o
    for c,name in [(i,'in'),(o,'out'),(j,'amplification')]:
        rec.update(log_contrast(v,c,name))
        rec.update(log_contrast(v,c-np.roll(c,4),name+'_relative'))
    rec.update(interval(v,j,i,'jump_per_inner'))
    k=np.roll(i,8)
    rec.update(interval(v,j,k,'joint'))
    rec.update(interval(v,j,np.roll(j,8),'jump_share'))
    return rec


def compute(a,b,sel,label,**kw):
    rows=[]
    for name,q in b.items():
        v=analyze(a,np.column_stack([q,b['remote'],b['combined']]),sel,**kw)
        rows.append(dict(variant=label,window=name,**stats(v)))
    return rows


def variants(a,p):
    k=selections(a,'separated',6)
    ref=a.ref.values
    exact=a.match.values
    close=exact&(abs((a.zs.values-a.z.values)/(1.+a.zs.values))<.002)
    theta=a.r500.values*arcmin_mpc(a.z.values)
    b=edges(p,ref)
    out=compute(a,b,k,'base')
    out+=compute(a,b,k,'wide_blocks',width=12.)
    for label,z in [('spec',a.spec==1),('photo',a.spec==0),('low',a.z<=.7),('high',a.z>.7),
                    ('inside', (ref>=.48)&(ref<1.)),('agree',close),
                    ('N10',a.Ngal>=10),('i',a.source==1),('no_i',a.source==2),
                    ('strict',(a.guard8>=.8)&(a.guard30>=.85)),('small',theta<1.15),('large',theta>=1.15)]:
        out+=compute(a,b,k&np.asarray(z),label)
    out+=compute(a,edges(p,a.zs.values),k&exact,'exact')
    for scheme in ['raw','deep','no_imaging']:
        out+=compute(a,edges(p,ref,scheme),k,scheme)
    for h in [.1,.15,.25]:
        out+=compute(a,edges(p,ref,h=h),k,f'h{h:.2f}')
    return pd.DataFrame(out)


def annuli(a,p,scheme='base'):
    r=np.round(np.arange(.4,2.81,.1),4)
    k=selections(a,'separated',6)
    w=scaled(p,scheme)
    idx=np.searchsorted(r,p['x'],side='right')-1
    bins=windows(p,a.ref.values)
    rows=[]
    for j,lo in enumerate(r[:-1]):
        y=idx==j
        v=p['i'][y]*2+p['g'][y]
        data={}
        for key,b in bins.items():
            data[key]=np.bincount(v,weights=w[y]*b[y],minlength=2*len(a)).reshape((-1,2))
        z=analyze(a,np.column_stack(list(data.values())),k)
        labels=list(data)
        ident=np.eye(len(labels)*2)
        c=ident[::2]-ident[1::2]
        for l,key in enumerate(labels):
            i=c[l]
            rr=i-c[labels.index('remote')]
            d=dict(scheme=scheme,window=key,x0=lo,x1=r[j+1],data=z['avg'][2*l],background=z['avg'][2*l+1],
                   **log_contrast(z,i,'ratio'),**log_contrast(z,rr,'relative'))
            if key=='separated':
                d.update(interval(z,i,c[labels.index('combined')],'excess_share'))
            rows.append(d)
    return pd.DataFrame(rows)


if __name__=='__main__':
    a,p=inputs()
    d=variants(a,subset(p,.74,1.26))
    d.to_csv(OUT/'projected_edge.csv',index=False,float_format='%.12g')
    print(d[d.variant=='base'][['window','inside','outside','in','out','amplification','amplification_relative',
          'amplification_relative_lo','amplification_relative_hi','jump_per_inner','joint','jump_share']].round(4).to_string(index=False),flush=True)
    p=subset(p,.4,2.8)
    pd.concat([annuli(a,p,scheme) for scheme in ('base','deep','raw')]).to_csv(
        OUT/'projected_annuli.csv',index=False,float_format='%.12g')
