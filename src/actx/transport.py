"""S3. Uniform score bounds under joint limits on count and richness changes."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t
from .pivotal_analysis import PATH,OUT,selections
from .pivotal_pairs import INFO
from .measure import sky_blocks


def family():
    rows=[]
    for n in range(6,16):
        for l in range(10,21,2):
            for m in [1,2,3]:
                for d in range(16) if m==1 else [0,5,10]:
                    rows.append(('gain',n,l,m,d,n+m,l+d,1))
            for c in [1.25,1.5,2.]:
                rows.append(('scale',n,l,1,c,n+1,l*c,1))
            rows.append(('loss',n,l,0,0.,n,l,-1))
    return pd.DataFrame(rows,columns=['model','n','L','m','amount','n_in','L_in','sign'])


def tails(blocks,counts,richness,weights,cuts,groups):
    """Rectangular survivor sums in every cell for a set of correlated cuts."""
    nmax=cuts.n_in.max()
    bins=np.unique(np.r_[cuts.L,cuts.L_in])
    size=(groups,nmax+1,len(bins)+1)
    rr=np.searchsorted(bins,richness,side='right')
    idx=np.ravel_multi_index((blocks,np.minimum(nmax,counts),rr),size)
    def reduce(w,number,value):
        hist=np.bincount(idx,weights=w,minlength=np.prod(size)).reshape(size)
        c=hist[:,::-1,::-1].cumsum(axis=1).cumsum(axis=2)[:,::-1,::-1]
        return c[:,number,np.searchsorted(bins,value)+1]
    wi=reduce(weights[:,0],cuts.n_in,cuts.L_in)
    wo=reduce(weights[:,1],cuts.n,cuts.L)
    ni=reduce(None,cuts.n_in,cuts.L_in).sum(axis=0)
    no=reduce(None,cuts.n,cuts.L).sum(axis=0)
    return ni,no,wi,wo


def stats(a,q,key,keep,g,cells,cuts,minimum=5000):
    n=keep.sum()
    b=g[keep]
    count=np.bincount(b,minlength=cells)
    B=(count>0).sum()
    ni,no,wi,wo=tails(b,a.Ngal.values[keep].astype(int),a.richness.values[keep],q[keep],cuts,cells)
    use=(ni>=minimum)&(no>=minimum)
    df=cuts[use].reset_index(drop=True).copy()
    df['window']=key
    df['targets']=n
    df['blocks']=B
    df['sample_in']=ni[use]
    df['sample_out']=no[use]
    i,o=wi[:,use],wo[:,use]
    df['inside']=i.sum(axis=0)/n
    df['outside']=o.sum(axis=0)/n
    r=(i-o)*df.sign.values
    avg=r.sum(axis=0)/n
    score=(r-count[:,None]*avg)/n*np.sqrt(B/(B-1))
    se=np.sqrt((score*score).sum(axis=0))
    assert (se>0.).all()
    z=score/se
    df['estimate']=avg
    df['se']=se
    df['t']=avg/se
    df['p']=t.sf(avg/se,B-1)
    df['max_variance']=(z*z).max(axis=0)
    df['effective']=1./(z**4).sum(axis=0)
    return df,z


def simultaneous(df,z,seed=561028,draws=9999):
    rng=np.random.default_rng(seed)
    m=[]
    for j in range(0,draws,512):
        noise=rng.standard_normal((min(512,draws-j),len(z)))
        m.append((noise@z).max(axis=1))
    s=np.sort(np.concatenate(m))
    size=len(df)
    df=df.copy()
    df['family']=size
    df['simultaneous_p']=(draws+1-np.searchsorted(s,df.t,side='left'))/(draws+1)
    df['bonferroni_p']=np.minimum(1.,df.p*size)
    k=np.quantile(s,.95,method='higher')
    df['critical']=k
    df['lower']=df.estimate-df.se*k
    df['lower_t']=df.estimate-df.se*t.ppf(1.-.05/size,df.blocks-1)
    return df


def assemble(a,qdict,cuts=None,width=6.,offset=0.,subset=None,minimum=5000):
    if cuts is None:
        cuts=family()
    if subset is None:
        subset=np.ones(len(a),bool)
    cells,g=np.unique(sky_blocks(a.ra.values,a.dec.values,width,offset),return_inverse=True)
    rows=[]
    z=[]
    for key,q in qdict.items():
        keep=selections(a,key,6)&subset
        r,s=stats(a,q,key,keep,g.ravel(),len(cells),cuts,minimum)
        rows.append(r)
        z.append(s)
    return pd.concat(rows,ignore_index=True),np.column_stack(z)


def inputs():
    a=pd.read_csv(INFO,float_precision='round_trip')
    with np.load(PATH) as z:
        np.testing.assert_equal(z['ids'],a.id.values)
        q={key:z[key] for key in ['primary','separated']}
    return a,q


def main():
    start=monotonic()
    a,q=inputs()
    data,score=assemble(a,q)
    df=simultaneous(data,score)
    df.to_csv(OUT/'transport_grid.csv',index=False,float_format='%.12g')
    print('family',len(df),'critical',df.critical.iloc[0],flush=True)
    best=df.groupby(['window','model','m','amount']).t.idxmax()
    peak=df.loc[best].copy()
    peak.to_csv(OUT/'transport_max.csv',index=False,float_format='%.12g')
    print(peak[['window','model','m','amount','n','L','sample_in','estimate','se','t','lower','lower_t',
                'simultaneous_p','max_variance']].round(5).to_string(index=False))
    print('seconds',round(monotonic()-start,2))


if __name__=='__main__':
    main()
