"""Coordinate-boundary diagnostics for the released WH24 row set."""
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from .exclusion import read,wh_table
from .bridge_pairs import make
from .cap_mask import good_caps
from .fetch import ROOT,DERIVED

CUT=(1.48,1.49)


def discovery():
    """Reconstruct the exploratory spectroscopic optical count scan."""
    w=wh_table()
    w=w[(w.spec==1)&w.z.between(.08,.70)&w.dec.between(-64.,25.)]
    p=make(w,.1,8.,48000.,amin=1.5,amax=24.)
    p=p[good_caps('mask',p.ra.values,p.dec.values,1.6*p.sep.values+6.)]
    print('Original scan',len(p),'deep inside',((p.eta<.75)&(abs(p.dv)<16000)).sum())
    p.to_csv(DERIVED/'wide_spec.csv',index=False)
    v=np.array([0.,1.5,2.5,4,6,8,10,12,14,16,20,24,32,40,48])*1000
    x=[0.,.25,.50,.75,1.,1.25,1.5,2.,3.,4.,8.]
    tab=pd.crosstab(pd.cut(abs(p.dv),v,include_lowest=True),pd.cut(p.eta,x,include_lowest=True))
    assert tab.values.sum()==len(p)
    tab.to_csv(ROOT/'results/discovery_census.csv')


def edges(p,w):
    i,j=p.i.values,p.j.values
    a=w.ra.values[i]
    b=w.ra.values[j]
    raw=abs(a-b)
    delta=(b-a+180.)%360-180.
    dang=abs(w.dec.values[i]-w.dec.values[j])
    lo=np.minimum(a,a+delta)
    hi=np.maximum(a,a+delta)
    split=raw>180.
    cats=np.select([split,abs(delta)>.5,dang>.5,
                    np.floor(lo/10)!=np.floor(hi/10),p.q.values>=1.499],
                   ['RA_zero','wide_RA','wide_Dec','tens_RA','near_limit'],default='other')
    return pd.DataFrame(dict(lo=lo,hi=hi,delta=abs(delta),ddec=dang,seam=split,
                             category=cats,nspec=w.spec.values[i]+w.spec.values[j]))


def crossings(lo,hi,phase):
    """Indices of pairs crossing integer+phase meridians. Include multiple crossings."""
    low=np.floor(lo-phase).astype(int)
    high=np.floor(hi-phase).astype(int)
    n=high-low
    idx=np.repeat(np.arange(len(lo)),n)
    num=1+low[idx]+np.arange(len(idx))-(n.cumsum()-n)[idx]
    return idx,num%360


def disjoint(i,j,seed=19512):
    use=np.zeros(len(i),bool)
    seen=set()
    for k in np.random.default_rng(seed).permutation(len(i)):
        if i[k] in seen or j[k] in seen:
            continue
        use[k]=True
        seen.update((i[k],j[k]))
    return use


def compare(p,e):
    # Conservative interior against a local outer angular annulus and a redshift sideband.
    # These control for longitude coverage only under an exchangeability assumption.
    inside=(p.q.values<CUT[0])&(p.v.values<CUT[1])
    angular=(p.q.values>=1.55)&(p.q.values<2.98)&(p.v.values<CUT[1])
    red=(p.q.values<CUT[0])&(p.v.values>=1.52)&(p.v.values<2.)
    small=(e.delta.values<.5)&(e.ddec.values<.5)
    fresh=e.nspec.values!=2
    out=[]
    for phase in [0.,.25,.5,.75]:
        idx,loc=crossings(e.lo.values,e.hi.values,phase)
        for name,mask in [('all',np.ones(len(e),bool)),('compact',small),
                          ('fresh',fresh&small),('fresh_disjoint',fresh&small),
                          ('photo',small&(e.nspec.values==0))]:
            take=mask[idx]&(inside|angular|red)[idx]
            i=idx[take]
            mer=loc[take]
            if name=='fresh_disjoint':
                use=disjoint(p.i.values[i],p.j.values[i])
                i,mer=i[use],mer[use]
            a,b,c=[np.bincount(mer[which[i]],minlength=360) for which in (inside,angular,red)]
            t=pd.DataFrame(dict(sample=name,phase=phase,meridian=np.arange(360)+phase,inside=a,outer=b,redshift=c))
            for col,k in [('joint',b+c),('annulus',b),('red',c)]:
                # One-sided Fisher conditional test of the meridian vs the remaining meridians.
                # Do not assign a p-value to the all-edge diagnostic with repeated crossings.
                if name!='all':
                    prob=hypergeom.sf(a-1,a.sum()+k.sum(),a.sum(),a+k)
                    t[col+'_p']=prob
                    t[col+'_bonf']=np.minimum(1.,360*prob)
            out.append(t)
    return pd.concat(out,ignore_index=True)


def graph(p):
    ids,inv=np.unique(np.r_[p.i.values,p.j.values],return_inverse=True)
    i,j=np.split(inv,2)
    m=coo_matrix((np.ones(len(i)),(i,j)),shape=(len(ids),len(ids)))
    n,g=connected_components(m,directed=False)
    return dict(pairs=len(p),entries=len(ids),components=n,
                largest=int(np.bincount(g).max(initial=0)),excess=len(ids)-n)


def cases(p,w,e):
    rows=[]
    detail=None
    for label,q,v in [('conservative',*CUT),('nominal',1.5,1.5),('inner',1.45,1.45)]:
        take=(p.q<q)&(p.v<v)
        for tag in ['all','RA_zero','wide_RA','wide_Dec','tens_RA','near_limit','other']:
            use=take if tag=='all' else take&(e.category==tag)
            sub=e[use]
            rows.append(dict(cut=label,category=tag,**graph(p[use]),zero_spec=(sub.nspec==0).sum(),
                             one_spec=(sub.nspec==1).sum(),both_spec=(sub.nspec==2).sum()))
        if label=='nominal':
            f=p[take]
            detail=pd.concat([f[['sep','q','v']],e[take]],axis=1)
            detail['conservative']=(f.q<CUT[0])&(f.v<CUT[1])
            for key in ('i','j'):
                for field in ['id','ra','dec','z','r500','mass','spec','richness']:
                    detail[field+'_'+key]=w[field].values[f[key].values]
    return pd.DataFrame(rows),detail


def audit():
    w=wh_table()
    p=read(w)
    e=edges(p,w)
    count,cases_df=cases(p,w,e)
    print(count.head(14).to_string(index=False),flush=True)
    count.to_csv(ROOT/'results/window_counts.csv',index=False)
    cases_df.to_csv(ROOT/'results/window_cases.csv',index=False,float_format='%.11g')
    comp=compare(p,e)
    comp.to_csv(ROOT/'results/meridians.csv',index=False,float_format='%.9g')
    print(comp[comp.meridian==0].to_string(index=False),flush=True)
    for tag in ['compact','fresh','fresh_disjoint','photo']:
        sub=comp[(comp['sample']==tag)&(comp.meridian!=0)]
        print(tag,'maximum elsewhere',sub.inside.max(),'crossings',sub.inside.sum(),flush=True)


if __name__=='__main__':
    audit()
    discovery()
