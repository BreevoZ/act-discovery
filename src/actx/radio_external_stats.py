"""Z48. Spatial uncertainty for absolute external phases."""
import numpy as np
import pandas as pd
from . import radio_stats as s
from .measure import sky_blocks
from .lattice_classes import orient

rp,p,r=s.rp,s.p,s.r
write=rp.write
STAT=['cos','cos_x','cos_y','oriented_x','oriented_y','joint']


def pixel(ra,dec):
    return (21600.-120.*ra)%43200.,7560.+120.*dec


def harmonic(ra,dec,period=3.):
    x,y=pixel(ra,dec)
    return np.exp((2j*np.pi/period)*np.column_stack([x%period,y%period]))


def values(c,wx,wy):
    x,y=c.real.T
    u,v=c.imag.T
    return np.column_stack([.5*(x+y),x,y,wx*u/np.sqrt(.75),wy*v/np.sqrt(.75),x*y])


def totals(index,v,n):
    v=np.asarray(v)
    return np.stack([np.bincount(index,weights=x,minlength=n) for x in v.T],axis=1)


def grouped(block,v):
    b,j=np.unique(block,return_inverse=True)
    return b,totals(j,v,len(b))


def ratio(num,den):
    if den.sum()<=0 or np.any(den.sum()-den<=0.):
        raise ArithmeticError('weak excess')
    z=num.sum(axis=0)/den.sum()
    loo=(num.sum(axis=0)-num)/(den.sum()-den)[:,None]
    se=np.sqrt((len(den)-1.)*np.mean((loo-loo.mean(axis=0))**2,axis=0))
    return z,se,loo


def measure(out,key,sky,on,off,numerator,main=False,block_table=True):
    """Ratio of excess phase totals to excess counts. Num can be signed."""
    b,t=grouped(sky,np.column_stack([on,off,numerator]))
    den=t[:,0]-t[:,1]
    num=t[:,2:]
    z,se,loo=ratio(num,den)
    base=dict(**key,fields=len(sky),blocks=len(b),active=np.count_nonzero(num[:,0]),
              on=t[:,0].sum(),off=t[:,1].sum(),net=den.sum())
    for j,k in enumerate(STAT):
        row=dict(**base,statistic=k,value=z[j],se=se[j],numerator=num[:,j].sum(),
             min_delete=loo[:,j].min(),max_delete=loo[:,j].max())
        out['external'].append(row)
        if main and j==0:
            draws=s.distribution(den,num[:,0],187424)
            if len(draws)<9900:
                raise ArithmeticError('insufficient replicates')
            low,high=np.percentile(draws,[2.5,97.5])
            norm=np.linalg.norm(num[:,0])
            ps=s.st.sign(num[:,0:1]/norm,n=99999)[0]
            out['external_test'].append(dict(**row,lo95=low,hi95=high,draws=9999,valid=len(draws),
                               signs=99999,p=ps,stat=num[:,0].sum()/norm))
            if block_table:
                for j,unit in enumerate(b):
                    out['external_blocks'].append(dict(tag=key['tag'],method=key['method'],unit=unit,
                          on=t[j,0],off=t[j,1],cos=num[j,0],cos_x=num[j,1],cos_y=num[j,2]))


def finish(out):
    t=out['external_test']
    if len(t)!=4:
        raise ValueError('family')
    for row,prob in zip(t,s.st.holm([q['p'] for q in t])):
        row['holm']=prob
    for k,data in out.items():
        write(k,data)
    print(pd.DataFrame(t)[['tag','method','fields','net','value','se','lo95','hi95','p','holm']].to_string(index=False))
