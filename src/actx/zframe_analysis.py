"""V6. Signed DESI tracer contrasts toward vs away from the catalog redshift."""
import numpy as np
import pandas as pd
from scipy.stats import t
from .zframe_counts import parents,load,area,RMAX,VEDGE
from .matched_literal import direct_pairs
from .balance import build
from .matched_analysis import OUT,holm

RINGS={'inner':(.2,3.),'outer':(3.,8.),'field':(8.,30.),'far':(30.,60.)}
TEST=['outer','field']
BANDS={'test':(.015,.065),'near':(.005,.015),'core':(0.,.005),
       'first':(.015,.035),'second':(.035,.065),'remote':(.065,.08),
       'broad':(.005,.065),'shifted':(.025,.055)}
CONTROL=['e','abs_e','e2','sign_e2','ze']
OPTICAL=['logM','bcg','z','ref','e','abs_e','e2','sign_e2','ze','zW1','zmag',
         'w1mag','guard8','guard30','Ngal','logR','source']


def select(a):
    return (a.spec.values==0)&(a.abs_e.values>=.01)&(a.abs_e.values<.04)


def design(q,ordering='logM',style='spline',extra=CONTROL,restriction=None,same=True):
    sign=(q.e.values>=0.).astype(int)
    key=q.source.values+10*sign if same else q.source.values
    p=direct_pairs(q.assign(mass=q[ordering].values,source=key))
    i,j,w=p
    if same:
        np.testing.assert_array_equal(sign[i],sign[j])
    return build(q,ordering,style,extra=extra,restriction=restriction,positions=p)


def interval(lo,hi,edges):
    i,j=[np.flatnonzero(edges==v).item() for v in [lo,hi]]
    if j<=i:
        raise ValueError('Invalid interval')
    return slice(i,j)


def wings(x,ratio,mean,ring,window):
    lo,hi=RINGS[ring]
    h=interval(lo,hi,np.r_[0.,RMAX])
    g=interval(*window,VEDGE)
    exp=mean[:,g].sum(axis=1)*(area(hi)-area(lo))
    if (exp<=0.).any():
        raise ValueError('Empty survey expectation')
    y=x[:,:,h,g,:].sum(axis=(2,3))
    return y[:,0],y[:,1]*ratio,exp


def orient(g,sign):
    """Columns indexed foreground first. Orient by sign(e), then add sides for even part."""
    o=(g[:,1]-g[:,0])*sign
    m=g.mean(axis=1)
    return o,m


def quantify(g,b,s,sign):
    d=g-b
    o,m=orient(d/s,sign)
    common_odd,common_even=orient(d/s.mean(axis=1,keepdims=True),sign)
    go,gm=orient(g/s,sign)
    bo,bm=orient(b/s,sign)
    u,r=orient(d,sign)
    return dict(odd=o,even=m,toward=m+o/2.,away=m-o/2.,gal_odd=go,gal_even=gm,
                back_odd=bo,back_even=bm,common_odd=common_odd,common_even=common_even,
                count_odd=u,count_even=r,expect=s.mean(axis=1))


def align(e):
    return np.where(e>=0.,1.,-1.)


def variables(z,sign,rings=TEST,bands=('test',),full=True):
    y={}
    for key in rings:
        for name in bands:
            a=quantify(*wings(*z,key,BANDS[name]),sign)
            for k,y0 in a.items():
                if full or k in ('odd','even','back_odd','back_even'):
                    y[f'{key}_{name}_{k}']=y0
    return pd.DataFrame(y)


def arrays(loaded,k):
    x,r,mean=loaded
    return x[k],r,mean[k]


def diag(f,v):
    return dict(field=f.names[v],estimate=f.mean[v],se=f.se[v],blocks=len(f.block))


def run():
    a=parents()
    k=select(a)
    q=a[k].reset_index(drop=True)
    assert len(q)==26956 and q.match.all()
    z=arrays(load(a),k)
    v=variables(z,align(q.e.values),RINGS,BANDS)
    y=pd.concat([q[OPTICAL],v],axis=1)
    d=design(q)
    f=d.evaluate(y)
    print(d.meta,flush=True)
    rows=[]
    for r in TEST:
        key=r+'_test_'
        j=f.names.index(key+'odd')
        stat=f.mean[j]/f.se[j]
        even=f.names.index(key+'even')
        rows.append(dict(ring=r,**diag(f,j),t=stat,p=t.cdf(stat,len(f.block)-1),
                         even=f.mean[even],se_even=f.se[even],cov=f.cov[j,even],
                         toward=f.mean[f.names.index(key+'toward')],away=f.mean[f.names.index(key+'away')],
                         npos=(q.e.values>0.).sum(),nneg=(q.e.values<0.).sum(),
                         high_e_fraction=d.degree[q.e.values>0.].sum()/2.,
                         expected=y[key+'expect'].mean(),dlogM=d.net@q.logM.values,
                         support=d.meta['support'],pairs=d.meta['pairs']))
    tb=pd.DataFrame(rows)
    tb['holm_2']=holm(tb.p.values)
    print(tb.to_string(index=False),flush=True)
    fields=pd.DataFrame([dict(**diag(f,v),average=y[name].mean(),high=d.u@y[name].values[d.i],
                             low=d.u@y[name].values[d.j]) for v,name in enumerate(f.names)])
    cov=[]
    names=[n for n in f.names if ('_test_' in n and n.split('_')[0] in TEST) or n=='logM']
    for n in names:
        row=f.cov[f.names.index(n),[f.names.index(m) for m in names]]
        cov.append(dict(field=n,**dict(zip(names,row))))
    for suffix,w in [('primary',tb),('balance',[d.meta]),('fields',fields),('cov',cov)]:
        pd.DataFrame(w).to_csv(OUT/('zframe_'+suffix+'.csv'),index=False,float_format='%.12g')


if __name__=='__main__':
    run()
