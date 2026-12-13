"""Z24. Conditional estimates, tests and foreground sensitivity thresholds."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_bound_sky as d,angular_pair_stats as s
from .compact import write_csv

FAMILY=4
LEVEL=.05
ILLUSTRATION=.1  # microkelvin per unit magnitude


def sensitivity(value,se,n,unit,common,angle,level=LEVEL):
    if (n<3 or min(se,unit,angle)<=0. or not 0.<level<1. or
            (np.isfinite(common) and not 0.<common<=unit+1.e-9)):
        raise ValueError('bounds')
    lower=value-student.isf(level/FAMILY,n-1)*se
    allowed=lower-ILLUSTRATION*unit
    return dict(lower=lower,L_point=max(0.,value)/unit,L_low=max(0.,lower)/unit,
                common_point=max(0.,value)/common,common_low=max(0.,lower)/common,
                K_low=max(0.,lower)/angle,illustration=allowed,
                K_remaining=max(0.,allowed)/angle,
                p_sensitivity=student.sf((value-ILLUSTRATION*unit)/se,n-1))


def support(wave,info,common,meta,tables):
    x={k:v.sum() for k,v in info.items()}
    den=x['exposure']
    bound=x['transport']/den
    angle=x['angular']/den
    row=dict(**meta,exposure=den,info=den**2/x['energy'],n=int(x['n']),sites=int(x['sites']),
             pairs=int(x['pairs']),strata=int(x['nh']),peak=info['exposure'].max()/den,
             bound=bound,common=common,angle=angle,walk=x['walk']/den**2,
             even=x['even']/den,abs=x['abs']/den,tail=x['tail']/den)
    tables['support'].append(row)
    val=np.linalg.norm(wave.sum(axis=0)/den,axis=-1)
    for k,m in enumerate(d.d.px.WAVE):
        sq=val[k]**2
        tables['wave'].append(dict(**meta,wavelength=m,rms=np.sqrt(sq.mean()),
              peak_phase=np.sqrt(2.*sq.max()),power=sq.mean(),direction_mc=sq.std(ddof=1)/np.sqrt(len(sq))))
    return bound,angle


def evaluate(block,fit,base,meta,unit,common,angle,selected,tables):
    value=np.stack([fit[0],fit[0]-base[0]])
    infl=np.stack([fit[1],fit[1]-base[1]],axis=1)
    reps=2 if np.linalg.norm(value[1])+np.linalg.norm(infl[:,1])>1.e-10 else 1
    for width,offset in (s.GEO if selected else [s.GEO[0]]):
        groups=s.merge_blocks(block,width,offset)
        y=s.group_sum(infl,groups)
        m=len(y)
        se=np.linalg.norm(y,axis=0)*np.sqrt(m/(m-1.))
        if (se[:reps]<=0.).any() or not np.isfinite(se).all():
            raise ArithmeticError('paired uncertainty')
        if selected:
            sp,st=s.primary_sign(y[:,:,:4],value[:,:4],65535 if width==6. else 16383,51427)
        for j,kind in enumerate(['value','minus_zero'][:reps]):
            for f,field in enumerate(d.ap.FIELDS):
                if f>1 and width!=6.:
                    continue
                for i,radius in enumerate(d.ap.RADII):
                    h=2*f+i
                    u,e=value[j,h],se[j,h]
                    row=dict(**meta,kind=kind,width=width,offset=offset,regions=m,field=field,radius=radius,
                             value=u,se=e,t=u/e,upper=student.sf(u/e,m-1),p=2*student.sf(abs(u)/e,m-1))
                    if f<2:
                        if selected:
                            row.update(sign_upper=sp[j,h],sign=st[j,h])
                        if not j:
                            bounds=sensitivity(u,e,m,unit,common,angle)
                            tables['threshold'].append(dict(**row,unit=unit,common=common,angle=angle,**bounds))
                    tables['estimates'].append(row)


def adjust(tab,extra=False):
    ok=(tab.kind=='value')&tab.field.isin(['B','T'])
    for _,g in tab[ok].groupby(['case','penalty','width','offset']):
        if len(g)!=FAMILY:
            raise ValueError('primary family incomplete')
        tab.loc[g.index,'diagnostic']=s.holm(g.upper.to_numpy())
        if g.chosen.iloc[0]:
            tab.loc[g.index,'adjusted']=s.holm(g.upper.to_numpy())
            tab.loc[g.index,'sign_adjusted']=s.holm(g.sign_upper.to_numpy())
            if extra:
                tab.loc[g.index,'robust_adjusted']=s.holm(g.p_sensitivity.to_numpy())


def check(t):
    a=pd.read_csv(d.OUT/'angular_pair_estimates.csv')
    a=a[(a.case=='primary')&(a.method=='sign')&(a.width==6.)]
    b=t[(t.case=='primary')&(t.penalty==0.)&(t.kind=='value')&(t.width==6.)]
    joined=b.merge(a,on=['field','radius'],suffixes=('','_old'),validate='one_to_one')
    if len(joined)!=12:
        raise ValueError('reference')
    for name in ['value','se']:
        np.testing.assert_allclose(joined[name],joined[name+'_old'],atol=1.e-10,rtol=1.e-8)


def run():
    blocks,chosen,info,z,variants=d.collect()
    table={k:[] for k in ['support','wave','estimates','threshold','scores']}
    design=pd.read_csv(d.OUT/'even_bound_design.csv')
    old=s.estimate(info['exposure'][:,0],z['score'][:,0])
    for j,lam in enumerate(d.d.b.GRID):
        use=j==chosen
        meta=dict(case='primary',penalty=lam,chosen=use)
        measures={k:v[:,j] for k,v in info.items()}
        common=design.common.iloc[j]
        unit,angle=support(z['wave'][:,j],measures,common,meta,table)
        fit=s.estimate(measures['exposure'],z['score'][:,j])
        evaluate(blocks,fit,old,meta,unit,common,angle,use,table)
        if j in (0,chosen):
            for i,block in enumerate(blocks):
                row=dict(**meta,block=block,exposure=measures['exposure'][i])
                row.update({field+str(rad):z['score'][i,j,2*k+h]
                         for k,field in enumerate(d.ap.FIELDS) for h,rad in enumerate(d.ap.RADII)})
                table['scores'].append(row)
    for j,name in enumerate(d.VARIANTS):
        meta=dict(case=name,penalty=d.d.b.GRID[chosen],chosen=False)
        measures=dict(zip(d.d.INFO,variants['info'][:,j].T))
        unit,angle=support(variants['wave'][:,j],measures,np.nan,meta,table)
        fit=s.estimate(measures['exposure'],variants['score'][:,j])
        evaluate(blocks,fit,old,meta,unit,np.nan,angle,False,table)
    ts={k:pd.DataFrame(x) for k,x in table.items()}
    t=ts['estimates']
    u=ts['threshold']
    adjust(t)
    adjust(u,True)
    check(t)
    for key,frame in ts.items():
        write_csv(d.OUT/f'even_bound_{key}.csv',frame)
    print(t[t.chosen&(t.width==6.)&t.field.isin(['B','T','B_minus_T'])][
        ['kind','field','radius','value','se','p','adjusted','sign_adjusted']].round(6).to_string(index=False))
    print(u[u.chosen&(u.width==6.)][['field','radius','lower','L_point','L_low','common_low',
             'K_low','K_remaining','robust_adjusted']].round(6).to_string(index=False))
    print(t[(t.kind=='value')&(t.width==6.)&(t.radius==1.5)&(t.field=='B')][
        ['case','penalty','value','se','diagnostic']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
