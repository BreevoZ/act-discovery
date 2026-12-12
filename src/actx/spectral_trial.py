"""U2. Sensitivity curve and rejection boundary for each foreground alternative."""
import numpy as np
import pandas as pd
from .spectral_analysis import low_data,high_sample,regress,moment,OUT
from .spectral_bound import prepare,bound,frontier
from .index_test import minimum

OPTIONS=[('y4',),('cib',),('cib2',),('triple',),('polonly',),('tonly',),
         ('y4','polonly'),('cib','polonly'),('y4','cib')]
SIZES=[0.,.125,.25,.50,1.,1.5,2.,3.,4.]
LENS=['polonly','tonly','cibdeproj']


def setup(fit,f,band,names):
    keys=[m+'_'+band for m in ['cib4','baseline',*names]]
    b,s=moment(fit,f,keys)
    A=np.zeros((len(names)+1,2,2))
    scores=np.zeros((len(s),len(names)+1,2,2))
    A[0]=b[:2]
    scores[:,0]=s[:,:2]
    for i,key in enumerate(names):
        j=int(key in LENS)
        A[i+1,j]=b[i+2]-b[j]
        scores[:,i+1,j]=s[:,i+2]-s[:,j]
    return prepare(A,scores)


def series(sample,a,f,options=OPTIONS,sizes=SIZES,bands=('long','small')):
    rows=[]
    table=[]
    y=f[[m+'_'+b for m in ['cib4','baseline']+sorted({v for oft in options for v in oft})
                      for b in bands]].copy()
    fit=regress(a,y)
    for band in bands:
        b,s=moment(fit,y,['cib4_'+band,'baseline_'+band])
        x=s.reshape(len(s),4)
        ref=minimum(b,x.T@x*(len(s)/(len(s)-1)))
        for option in options:
            label='+'.join(option)
            M,W=setup(fit,y,band,option)
            info=dict(sample=sample,band=band,n=len(a),blocks=fit['blocks'],choice=label,
                      initial=ref['q'])
            for r in sizes:
                z=bound(M,W,[r]*len(option),tol=1.e-4,budget=60000)
                if r==0.:
                    assert z['lower']-1.e-8<=ref['q']<=z['upper']+1.e-8
                if r==1.:
                    info['one_low']=z['lower']
                    info['one_high']=z['upper']
                    info['p_one']=z['p']
                rows.append(dict(sample=sample,band=band,choice=label,radius=r,**z))
            for level,tag in [(.05,'nominal'),(.0125,'bonf')]:
                l,u,kind=frontier(M,W,level)
                info[tag+'_lo']=l
                info[tag+'_hi']=u
                info[tag+'_set']=kind
            table.append(info)
            print(sample,band,label,round(info['one_low'],4),round(info['one_high'],4),
                  round(info['nominal_lo'],4),info['nominal_set'],flush=True)
    return rows,table


def run():
    rows=[]
    results=[]
    for sample,read in [('high',high_sample),('low',low_data)]:
        a,f,ok,_=read()
        k=np.ones(len(a),bool) if sample=='high' else a.external.values
        for tag,use,kw in [('',k,dict()),('_cib',k&ok,dict(options=[('cibdeproj',),('y4','cibdeproj')])),
                     ('_common_guard',a.external.values,dict(sizes=[0.,1.],bands=['long'])),
                     ('_all',np.ones(len(a),bool),dict(sizes=[0.,1.],bands=['long']))]:
            if tag in ['_all','_common_guard'] and np.array_equal(k,use):
                continue
            curve,x=series(sample+tag,a[use],f.loc[use],**kw)
            rows+=curve
            results+=x
    pd.DataFrame(rows).to_csv(OUT/'spectral_curve.csv',index=False,float_format='%.12g')
    pd.DataFrame(results).to_csv(OUT/'spectral_limits.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()

