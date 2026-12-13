"""Z19. Coverage and correlation of tracer proxies. No microwave products used."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_data as d
from .compact import write_csv

COLUMNS=[(r+'_'+m,d.vector(r,m)) for r in d.REFERENCES for m in d.MODES]
COLUMNS+=[(x,d.vector(x)) for x in ['cross_even','own_even','perm','perm_even','cross_raw','own_raw','perm_raw','old','one']]
LABELS=[u for u,w in COLUMNS]
MATRIX=np.column_stack([w for u,w in COLUMNS])


def normalize(z,mat=MATRIX):
    g=z['gram'][:,0]
    n=z['nt'][:,0]
    gram=np.swapaxes(mat,0,1)@g@mat
    v=gram.diagonal(axis1=1,axis2=2)/n[:,None]
    if (v<-1.e-10).any():
        raise ArithmeticError('invalid Gram')
    rms=np.sqrt(np.maximum(v,0.))
    supported=rms>1.e-9
    inv=np.divide(1.,rms,out=np.zeros_like(rms),where=supported)
    return rms,supported,gram*inv[:,None,:]*inv[:,:,None]/n[:,None,None]


def ratio(y,a):
    if a.sum()<=a.max():
        raise ValueError('insufficient exposure')
    b=y.sum()/a.sum()
    u=(y-a*b)/a.sum()
    err=np.linalg.norm(u)*np.sqrt(len(a)/(len(a)-1))
    return b,err


def statistics(name,z,info,tables):
    n=z['nt'][:,0]
    block=z['block']
    rms,valid,gram=normalize(z)
    base=LABELS.index('cross_primary')
    if not valid[:,[base,LABELS.index('own_primary'),LABELS.index('perm'),LABELS.index('old')]].all():
        raise AssertionError('primary RMS')
    np.testing.assert_allclose(gram[:,base,LABELS.index('one')],0.,atol=1.e-10)
    cov=z['permcov']
    expected=np.stack([d.k.variance(cov[:,r],d.weights('primary')).sum(axis=1)
                       for r in range(2)],axis=1)
    alignment={}
    pairs=[(ref+'_'+mode,k) for mode in d.MODES for ref in d.REFERENCES
           for k in ['cross_primary','own_primary','old','perm','cross_even','own_even'] if k!=ref+'_'+mode]
    pairs+= [('cross_primary','cross_raw'),('own_primary','own_raw'),('perm','old'),
             ('cross_raw','own_raw'),('cross_raw','perm_raw')]
    for u,w in pairs:
        j,k=LABELS.index(u),LABELS.index(w)
        both=valid[:,j]&valid[:,k]
        weight=n*both
        score=gram[:,j,k]
        value,se=ratio(weight*score,weight)
        if not np.all(abs(score)<1.+1.e-10):
            raise ArithmeticError('RMS cross-product')
        tables['alignment'].append(dict(sample=name,first=u,second=w,n=weight.sum(),regions=both.sum(),
            value=value,se=se,t=value/se,p=2.*student.sf(abs(value/se),both.sum()-1),
            q10=np.quantile(score[both],.1),median=np.median(score[both]),q90=np.quantile(score[both],.9)))
        if u=='cross_primary':
            alignment[w]=score
    tbl=info['counts']
    ok=np.flatnonzero(info['take'])
    flags=np.zeros(len(tbl),int)
    flags[ok]=np.where(info['usable'],2,1)
    ii=0
    for i,k in enumerate(info['block']):
        t,other,own=tbl[i]
        row=dict(sample=name,block=k,targets=t,cross=other,own=own,flag=flags[i])
        if flags[i]==2:
            if k!=block[ii]:
                raise ValueError('unaligned blocks')
            row.update(strict=z['nt'][ii,1],rank=z['rank'][ii])
            row.update({'rms_'+label:w for label,w in zip(LABELS,rms[ii])})
            row.update({'cos_'+label:w[ii] for label,w in alignment.items()})
            row.update(cross_noise=expected[ii,0],own_noise=expected[ii,1])
            ii+=1
        tables['regions'].append(row)
    for i,key in enumerate(d.REFERENCES):
        x=rms[:,LABELS.index(key+'_raw')]
        variance=(x*x)@n
        perm=rms[:,LABELS.index('perm_raw')]
        noise=expected[:,i]
        diag=ratio(perm**2*n,noise) if not i else (np.nan,np.nan)
        xp=rms[:,LABELS.index(key+'_primary')]
        tables['support'].append(dict(sample=name,reference=key,total=tbl[:,0].sum(),used=n.sum(),
            strict=z['nt'][:,1].sum(),regions=len(n),excluded=(flags==0).sum(),degenerate=(flags==1).sum(),
            peak=n.max()/n.sum(),effective=n.sum()**2/(n@n),rms=np.sqrt(variance/n.sum()),
            projected=np.sqrt((xp*xp)@n/n.sum()),power_ratio=variance/noise.sum(),
            shuffled_ratio=diag[0],shuffled_se=diag[1]))
        usage=z['usage'][:,i].sum(axis=0)
        for a in range(4):
            mode='ring'+str(a)
            parts=usage[:,a]/n.sum()
            model=d.k.variance(cov[:,i],d.weights(mode)).sum()
            coeff=d.vector(key,mode)
            fitted=(coeff@z['gram'][:,0]@coeff).sum()
            tables['shells'].append(dict(sample=name,reference=key,index=a,lower=d.k.EDGE[a],upper=d.k.EDGE[a+1],
                per_target=parts[0],norm=parts[1],hits=parts[2],outside=parts[3],
                model=model/n.sum(),measured=fitted/n.sum(),ratio=fitted/model))


def run():
    tables={key:[] for key in ['alignment','support','regions','shells']}
    for name,z,info in d.collect():
        statistics(name,z,info,tables)
    for key,data in tables.items():
        write_csv(d.OUT/f'shell_{key}.csv',pd.DataFrame(data))
    print(pd.DataFrame(tables['support']).round(4).to_string(index=False))
    frame=pd.DataFrame(tables['alignment'])
    print(frame[(frame['first']=='cross_primary')].round(4).to_string(index=False))


if __name__=='__main__':
    run()
