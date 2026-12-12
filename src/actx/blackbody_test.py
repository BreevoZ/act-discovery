"""Z2. Paired velocity and unweighted apertures across five related maps."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .blackbody import read as read_b
from .velocity_aperture import PIVOT,RADII,OUT,COLUMNS,sample,read
from .velocity_stats import PRIMARY,load,moments,groups,holm,resample

CHANNELS=['B']+COLUMNS
FIELDS=CHANNELS+['B_minus_T']+[i+'_minus_'+j for i,j in combinations(COLUMNS[1:],2)]


def channels(b,v):
    if v.shape!=b.shape+(4,):
        raise ValueError('Inconsistent data')
    diff=[v[...,i]-v[...,j] for i,j in combinations(range(1,4),2)]
    return np.concatenate([b[...,None],v,(b-v[...,0])[...,None],np.stack(diff,axis=-1)],axis=-1)


def summarize(tag,d,p,tab,n,mode):
    y,S,V=moments(tab.reshape(len(n),-1),n)
    m=y.reshape(tab.shape[1:])
    cov=S.reshape(tab.shape)
    err=V.diagonal().reshape(m.shape)**.5
    for a,r in enumerate(RADII):
        for j,k in enumerate(FIELDS):
            t=m[a,j]/err[a,j]
            record=dict(survey=tag,mode=mode,radius=r,field=k)
            selected=mode=='signed' and r==2.1
            name=None
            if selected and k in ['B','B_minus_T']:
                name='temperature'
            if selected and j>CHANNELS.index('triple')+1:
                name='y_differences'
            p2=2.*student.sf(abs(t),len(n)-1)
            u=student.sf(t,len(n)-1)
            yield 'aperture',dict(**record,n=len(d),groups=len(n),value=m[a,j],se=err[a,j],t=t,p=p2,
                                   excess=u,family=name,tail=u if k=='B' else p2)
            if name:
                for g,h in groups(cov[:,a,j,None],p['block']):
                    e=np.sqrt((h*h).sum()*len(h)/(len(h)-1))
                    yield 'geography',dict(**record,**g,groups=len(h),value=m[a,j],se=e,t=m[a,j]/e)
    for a,r in enumerate(RADII):
        j=np.arange(len(CHANNELS))+a*len(FIELDS)
        for i,k in combinations(range(len(CHANNELS)),2):
            v=V[j[i],j[k]]
            yield 'covariance',dict(survey=tag,radius=r,mode=mode,first=CHANNELS[i],second=CHANNELS[k],
                                    cov=v,r=v/err[a,i]/err[a,k])
    for j,b in enumerate(p['block']):
        for i,r in enumerate(RADII):
            yield 'scores',dict(survey=tag,mode=mode,radius=r,block=b,n=n[j],**dict(zip(CHANNELS,cov[j,i])))
    if mode=='signed':
        for j in (0,FIELDS.index('B_minus_T')):
            yield 'resample',dict(survey=tag,field=FIELDS[j],**resample(n,tab[:,PRIMARY,j],
                cov[:,PRIMARY,j],m[PRIMARY,j],6230+list(PIVOT).index(tag)))


def stats(tag):
    d=sample(tag)
    p=load(tag,d)
    b=read_b(tag,d)
    v=read(tag,d)
    g=d.groupby('block').indices
    signed=[]
    unsigned=[]
    for r in p['block']:
        k=g[r]
        z=channels(b[k],v[k])
        signed.append(np.einsum('i,ijk->jk',p['score'][k,0],z))
        unsigned.append(z.sum(axis=0))
    for mode,t in [('signed',np.stack(signed)),('mean',np.stack(unsigned))]:
        yield from summarize(tag,d,p,t,p['n'],mode)


def main():
    out={}
    for tag in PIVOT:
        for name,v in stats(tag):
            out.setdefault(name,[]).append(v)
    frames={k:pd.DataFrame(t) for k,t in out.items()}
    a=frames['aperture']
    for name,count in [('temperature',6),('y_differences',9)]:
        selected=a.family==name
        assert selected.sum()==count
        a.loc[selected,'holm']=holm(a.loc[selected,'tail'].values)
    ref=pd.read_csv(OUT/'velocity_aperture.csv')
    earlier=a[a['mode']=='signed'].merge(ref[ref.proxy=='primary'],left_on=['survey','radius','field'],
                right_on=['survey','radius','map'],validate='one_to_one',suffixes=['','_pre'])
    assert len(earlier)==len(PIVOT)*len(RADII)*len(COLUMNS)
    np.testing.assert_allclose(earlier[['value','se']],earlier[['value_pre','se_pre']],atol=1.e-11)
    for name,t in frames.items():
        t.to_csv(OUT/f'blackbody_{name}.csv',index=False,float_format='%.12g')
    print(a[a.family.notna()][['survey','field','value','se','t','tail','holm']].to_string(index=False))
    print(a[(a['mode']=='mean')&(a.radius==2.1)].pivot(index='survey',columns='field',values='value').round(6))


if __name__=='__main__':
    main()

