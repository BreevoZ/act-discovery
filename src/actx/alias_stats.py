"""Z9b. Compensate in angular radius and line separation and keep the signs."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import alias_pairs as p
from .compact import write_csv
from .inference import holm
from .ratios import fieller
from .selection_optical import area
from .dipole_regions import measure

OUT=p.win.OUT
SHELLS={'primary':(1.,10.),'nominal':(3.,10.),'inner':(1.,3.),'sub':(0.,1.)}
MID=(p.DV[1:]+p.DV[:-1])/2.
CORE=np.abs(MID)<800.
SIDE=(np.abs(MID)>=1250.)&(np.abs(MID)<2050.)
CORE_MINUS=CORE.astype(float)-SIDE


def angular(tab,bounds):
    lo,hi=np.searchsorted(p.ANG,bounds)
    a=tab[:,lo:hi].sum(axis=1)
    b=tab[:,-1]*area(*bounds)/area(15.,24.)
    return a,b


def estimate(num,den):
    """Ratios to the *same* unmarked outer count. Shapes G×channels and G."""
    base=den.sum()
    if base<=0 or (base-den<=0).any():
        raise ValueError('unsupported denominator')
    y=num.sum(axis=0)/base
    h=(num-den[:,None]*y)/base
    d=y-h*base/(base-den[:,None])
    np.testing.assert_allclose(h.sum(axis=0),0.,atol=5.e-11)
    return y,h,d


def merge(t,cap):
    sel=(np.ones(len(t['groups']),bool) if cap=='both' else t['groups'][:,1]==int(cap=='ngc'))
    b,i=np.unique(t['groups'][sel,0],return_inverse=True)
    x=np.zeros((len(b),*t['counts'].shape[1:]))
    np.add.at(x,i,t['counts'][sel])
    return b,x,t['eligible'][sel].sum(axis=0),t['n'][sel].sum()


def windows(x,l):
    start=2+l*p.SPAN
    r=x[:,start:start+len(MID),:]
    core=r[:,CORE].sum(axis=1)
    side=r[:,SIDE].sum(axis=1)
    return core-side,core,side,r,x[:,start+len(MID):start+p.SPAN]


def analyze(catalogs):
    rows=[]
    bins=[]
    shift=[]
    broad=[]
    for ref,data in catalogs.items():
        for cap in ['both','ngc','sgc']:
            b,tab,eligible,ntotal=merge(data,cap)
            for win,angles in SHELLS.items():
                if cap!='both' and win!='primary':
                    continue
                a,t=angular(tab,angles)
                d=a-t
                for mode,j in [('catalog',0),('unit',2)]:
                    if j and (cap!='both' or win!='primary'):
                        continue
                    denom=t[:,0,j]
                    info=dict(reference=ref,cap=cap,window=win,reference_weight=mode,n=ntotal,
                              supported=int((denom>0).sum()),background=denom.sum())
                    active=cap=='both' and win=='primary' and mode=='catalog'
                    def summarize(x):
                        return estimate(x[:,j:j+2],denom)
                    for kind,val in [('full',d[:,0]),('near',d[:,1]),('exclude',d[:,0]-d[:,1])]:
                        y,s,leave=summarize(val)
                        broad.extend(measure(dict(**info,selection=kind),['unit','mark'],y,s,b,leave,False))
                    for l,name in enumerate(p.LINES):
                        excess,peak,side,hist,offset=windows(d,l)
                        _,core,bands,_,_=windows(a,l)
                        _,out,_,_,_=windows(t,l)
                        y,s,leave=summarize(excess)
                        meta=dict(**info,line=name,eligible=int(eligible[l]),raw_core=core[:,2].sum(),
                            raw_side=bands[:,2].sum(),core_background=out[:,j].sum())
                        for row in measure(meta,['unit','mark'],y,s,b,leave,active and ref!='cmass'):
                            col=j+int(row['field']=='mark')
                            rows.append(dict(**row,core_num=peak[:,col].sum(),side_num=side[:,col].sum()))
                        if not active:
                            continue
                        for k,x in enumerate(MID):
                            f,s,drop=summarize(hist[:,k])
                            label=dict(**info,line=name,lo=p.DV[k],hi=p.DV[k+1])
                            bins.extend(measure(label,['unit','mark'],f,s,b,drop,False))
                        for k,v in enumerate(p.SHIFT):
                            f,s,drop=summarize(offset[:,k])
                            label=dict(**info,line=name,shift=v)
                            shift.extend(measure(label,['unit','mark'],f,s,b,drop,False))
    a=pd.DataFrame(rows)
    z=pd.DataFrame(broad)
    main=(a.cap=='both')&(a.window=='primary')&(a.reference_weight=='catalog')&(a.width==6)
    for ref in ['desi','sdss']:
        for field in ['unit','mark']:
            ix=main&(a.reference==ref)&(a.field==field)
            if ix.sum()!=4 or not np.isfinite(a.t[ix]).all():
                raise ValueError('line test family')
            pval=(student.sf(a.t[ix],a.regions[ix]-1) if field=='unit' else a.p[ix].values)
            a.loc[ix,'test_p']=pval
            a.loc[ix,'holm']=holm(pval)
    check=z[(z.reference=='cmass')&(z.cap=='both')&(z.selection=='full')&(z.reference_weight=='catalog')].copy()
    check['field']=check.field.replace({'mark':'exact'})
    ideal=pd.read_csv(OUT/'line_optical.csv')
    ideal=ideal[ideal['sample']=='all']
    u=check.merge(ideal,on=['window','field'],validate='one_to_one')
    if len(u)!=6:
        raise ValueError('Z9a match')
    for k in ['value','se']:
        np.testing.assert_allclose(u[k+'_x'],u[k+'_y'],atol=2.e-11)
    return a,z,pd.DataFrame(bins),pd.DataFrame(shift)


def fraction_summary(catalogs):
    """Descriptive decomposition of the broad signal, with its actual correlations."""
    rows=[]
    for ref,data in catalogs.items():
        b,t,eligible,n=merge(data,'both')
        for label in ['primary','nominal']:
            inside,outer=angular(t,SHELLS[label])
            totals=inside-outer
            narrow=sum(windows(totals,l)[0] for l in range(4))
            for j,term in enumerate(['unit','mark']):
                num=np.column_stack([totals[:,1,j],narrow[:,j],totals[:,0,j]])
                y,h,leave=estimate(num,outer[:,0,0])
                for pos,component in enumerate(['any_near','sum_narrow']):
                    q=[pos,2]
                    cov=h[:,q].T@h[:,q]*len(h)/(len(h)-1)
                    kind,lo,hi=fieller(*y[q],cov,len(h))
                    rows.append(dict(reference=ref,window=label,field=term,component=component,
                           n=n,regions=len(b),part=y[pos],se=np.sqrt(cov[0,0]),whole=y[2],
                           ratio=y[pos]/y[2],kind=kind,lo=lo,hi=hi,covariance=cov[0,1]))
    return pd.DataFrame(rows)


def displacement_support(s):
    d=p.win.elgs()
    x=np.sort(p.C*np.log1p(d.z.values))
    n=[]
    for row in s.itertuples():
        lo,hi=p.C*np.log1p(p.FG[row.reference])+p.LOG[p.LINES.index(row.line)]+row.shift
        n.append(np.searchsorted(x,hi-2050.)-np.searchsorted(x,lo+2050.,side='right'))
    s=s.assign(eligible=n)
    s['available']=(s.eligible>0)&(s.se>0)
    if (s.loc[s.eligible==0,'value']!=0).any():
        raise ValueError('shifted redshift selection')
    s.loc[~s.available,['value','se','t','p','delete_min','delete_max']]=np.nan
    return s


def main():
    catalogs=p.run()
    a,b,d,s=analyze(catalogs)
    s=displacement_support(s)
    write_csv(OUT/'line_fractions.csv',fraction_summary(catalogs))
    for k,table in [('aliases',a),('exclusion',b),('profile',d),('shifts',s)]:
        write_csv(OUT/('line_'+k+'.csv'),table)
    print(a[a.holm.notna()][['reference','line','eligible','raw_core','field','value','se','t','holm']].to_string(index=False))
    print(b[(b.reference=='cmass')&(b.cap=='both')&(b.window=='nominal')][
                     ['selection','field','value','se','t']].to_string(index=False))


if __name__=='__main__':
    main()
