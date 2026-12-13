"""Directional bounds on a mixture with a uniform angular component (Z13b)."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import quartet as q,quartet_fit as f,quartet_data as d,cluster_partition as cp
from .compact import write_csv
from .inference import holm

cm=f.cm
ANGLES=(10,15,20,25)
CAPS=['cap'+str(t) for t in ANGLES]
PRIMARY=['B']+CAPS
DIFF=['delta'+str(t) for t in ANGLES]
BANDS=['main','r3']
LABELS=BANDS+['r1','r2','equal','isolated','rich','wide','local']
PREDICT={'main':.12,'r3':.25}


def scores(v,angles=ANGLES):
    chart=(v-v[:,:1])@q.CHART.T
    n=np.linalg.norm(chart,axis=1)
    if v.shape[1:]!=(4,) or not np.all(n>0.) or not np.isfinite(n).all():
        raise ValueError('bad radial contrasts')
    s=np.abs(chart)/n[:,None]
    p=s*s
    e2=p[:,0]*p[:,1]+p[:,1]*p[:,2]+p[:,2]*p[:,0]
    e3=p.prod(axis=1)
    b=1.-35./4.*(e2-9.*e3)
    if not np.all(b<=1.+1.e-12):
        raise ValueError('upper envelope')
    result={'B':b}
    for theta in angles:
        a=np.deg2rad(theta)
        if not (0<a<.5*np.arccos(1./np.sqrt(3.))):
            raise ValueError('caps intersect')
        mu=np.cos(a)
        triple=s.sum(axis=1)/np.sqrt(3.)>=mu
        pair=s.max(axis=1)>=mu
        if (triple&pair).any():
            raise ValueError('non-disjoint directions')
        cap=pair|triple
        for name,ind,m in [('pair',pair,3),('triple',triple,4),('cap',cap,7)]:
            prefix=name+str(theta)
            prob=m*(1.-mu)
            result[prefix]=(ind-prob)/(1.-prob)
            result['p_'+prefix]=ind.astype(float)
        result['delta'+str(theta)]=result['cap'+str(theta)]-b
    return result


def augment(t,v):
    h=scores(v)
    np.testing.assert_allclose(h['B'],60./11.*(t.P6+7./48.*t.H),atol=3.e-14)
    return pd.concat([t,pd.DataFrame(h)],axis=1)


def north(tag):
    raw=d.vd.catalog(d.w.tracer(tag))
    lo,hi=d.w.LIMITS[tag]
    ref=raw[(raw.z>lo)&(raw.z<hi)]
    a=ref[ref.dec>25.].copy()
    a['block']=d.vd.cells(a)
    a=a[a.groupby('block').id.transform('size')>=300].reset_index(drop=True)
    x,v=q.sphere(a)
    row=q.cliques(x,v,q.C*np.log1p((lo,hi)))
    if not len(row):
        raise ValueError('empty sample')
    mean,r=q.means(v[row])
    y,dist,cost=q.geometry(x[row])
    ra,dec=q.coordinates(y)
    t=pd.DataFrame(dict(ra=ra,dec=dec,avg=mean,R=r))
    t['block']=d.vd.cells(t)
    t['local']=(a.block.values[row]==t.block.values[:,None]).all(axis=1)
    t['edge0']=dist.min(axis=1)
    t['N'],t['m']=q.environment(y,mean,*q.sphere(ref)).T
    t['density']=q.weight(t.m)
    for name,z in q.marks(v[row],cost).items():
        t[name]=z
    return augment(t,v[row]),row


def act(tag,key,cat):
    t,row=f.observation(tag,d.read(tag,key),cat)
    a,_=d.sample(tag)
    return augment(t,(q.C*np.log1p(a.z.values))[row]),row


def select(t,variant):
    # Optical north has no ACT status or source mask.
    return dict(main=True,r3=t.R>=1500.,r1=t.R<1000.,r2=(t.R>=1000.)&(t.R<1500.),
        equal=True,isolated=t.m==4,rich=t.m>4,wide=t.edge0>=2.5,local=t.local,
        within=t.get('act',0.)>0.,away=t.get('act',0.)==0.)[variant]


def put_areas(o,tag,place,t,row):
    variants=LABELS+(['within','away'] if place=='act' else [])
    for variant in variants:
        key=dict(tag=tag,place=place,variant=variant)
        sel=np.broadcast_to(select(t,variant),(len(t),))
        a=t.loc[sel]
        w=a.density.to_numpy() if variant!='equal' else np.ones(len(a))
        labels=f.MARKS+list(scores(np.array([[1.,1.,2.,2.]])))
        if variant not in BANDS:
            labels=f.MARKS+PRIMARY+['pair20','triple20','p_cap20','p_pair20','p_triple20']
        e,z,m=f.location(a.block.to_numpy(),w,a[labels].to_numpy(),labels)
        if len(e.block)<6:
            raise ValueError('insufficient regional support')
        take=row[sel].ravel()
        count=np.bincount(take)
        mass=np.bincount(take,weights=np.repeat(w,4))/(4.*w.sum())
        rec=dict(**key,obs=len(w),cells=len(e.block),spectra=np.sum(count>0),repeats=count.max(),
                 peak_member=mass.max(),mass=w.sum(),eff=w.sum()**2/(w@w),eff_member=1./(mass@mass),
                 avg_R=w@a.R/w.sum(),mean_m=w@a.m/w.sum(),mean_N=w@a.N/w.sum(),
                 mean_z=w@np.expm1(a.avg.to_numpy()/q.C)/w.sum(),
                 fraction_local=w@a.local/w.sum(),peak_region=m.max()/m.sum())
        o['counts'].append(rec)
        o['values'].extend(cm.describe(e,key))
        if variant in BANDS:
            use=['A','H','P6']+PRIMARY+DIFF
            o['geography'].extend(cm.describe(e.subset(use),key,True))
            for j,b in enumerate(e.block):
                r=dict(**key,block=b,mass=m[j])
                for name in use:
                    i=e.names.index(name)
                    r['total_'+name]=z[j,i]
                    r['score_'+name]=e.score[j,i]
                    r['deleted_'+name]=e.deleted[j,i]
                o['regions'].append(r)


def responses(o,tag,t):
    marks=['B','cap20','pair20','triple20']
    for variant in BANDS:
        a=t[t.R>=1500.] if variant=='r3' else t
        m=f.moments(f.group(a,variant),a.density.to_numpy(),a[f.CONTROLS].to_numpy(),
            a[marks].to_numpy(),a[f.DEPEND].to_numpy(),f.CONTROLS,marks,f.DEPEND)
        for name in marks:
            e,_,_,diag=m.solve(name)
            keys=dict(tag=tag,variant=variant,mark=name)
            o['response'].extend(cm.describe(e,dict(**keys,peak=diag['peak'],eff=diag['eff_blocks'])))
            o['response_geo'].extend(cm.describe(e.subset([f.Y,'act',f.T]),keys,True))


def adjust(o):
    v=pd.DataFrame(o['values'])
    is_north=v.place=='north'
    both=v.variant.isin(BANDS)
    confirm=is_north&both&(v.quantity=='B')
    ang=is_north&(v.variant=='main')&(v.quantity=='A')
    extra=is_north&both&v.quantity.isin(DIFF)
    v['family']='diagnostic'
    v['target']=0.
    v['raw_p']=v.p
    v['adjusted']=np.nan
    v.loc[confirm,'target']=v.loc[confirm,'variant'].map(PREDICT)
    for label,take,n in [('bound',confirm,6),('pairing',ang,3),('saturation',extra,24)]:
        assert take.sum()==n
        v.loc[take,'family']=label
        if label!='saturation':
            a=v.loc[take]
            v.loc[take,'raw_p']=student.sf((a.value-a.target)/a.se,a.df)
        v.loc[take,'adjusted']=holm(v.loc[take,'raw_p'].values)
    check=both&v.quantity.isin(PRIMARY)
    assert check.sum()==60
    v.loc[check,'low30']=v.loc[check,'value']-v.loc[check,'se']*student.ppf(1.-.05/30.,v.loc[check,'df'])
    v['lower']=v.value-v.se*student.ppf(.95,v.df)
    o['values']=v

    # Welch comparison on sky areas separated by >5 degrees. Surveys overlap within area.
    keys=['tag','variant','quantity']
    small=v.loc[both&v.quantity.isin(['A','H','P6']+PRIMARY),keys+['value','se','df','place']]
    joint=small[small.place=='north'].drop(columns='place').merge(
        small[small.place=='act'].drop(columns='place'),on=keys,suffixes=('_north','_act'),validate='one_to_one')
    joint['delta']=joint.value_north-joint.value_act
    var=joint.se_north**2+joint.se_act**2
    joint['se']=np.sqrt(var)
    joint['df']=var**2/(joint.se_north**4/joint.df_north+joint.se_act**4/joint.df_act)
    joint['p']=2.*student.sf(abs(joint.delta)/joint.se,joint.df)
    o['transfer']=joint
    a=pd.DataFrame(o['response'])
    use=(a['variant']=='main')&(a['mark']=='B')&a.quantity.isin([f.Y,'act'])
    assert use.sum()==6
    a.loc[use,'adjusted']=holm(a.loc[use,'p'].values)
    o['response']=a
    print(v.loc[confirm|ang,['tag','variant','quantity','value','se','target','adjusted','low30']].to_string(index=False))
    print(a.loc[use,['tag','quantity','value','se','adjusted']].to_string(index=False))


def run():
    from .fetch import DATA,raw,sha
    import json
    checks=json.loads((DATA/'checksums.json').read_text())
    for k in ['cmass_ngc','cmass_sgc','lrg_ngc','lrg_sgc']:
        if sha(raw(k))!=checks[k]['sha256']:
            raise ValueError('survey mismatch')
    o={k:[] for k in ['counts','values','regions','geography','response','response_geo']}
    cat=cp.Catalogs.read()
    for tag,key in d.keys(d.w.LIMITS).items():
        a,row=act(tag,key,cat)
        put_areas(o,tag,'act',a,row)
        responses(o,tag,a)
        del a,row
        a,row=north(tag)
        print(tag,'north',len(a),flush=True)
        put_areas(o,tag,'north',a,row)
        del a,row
    adjust(o)
    for name,items in o.items():
        write_csv(d.OUT/f'bound_{name}.csv',pd.DataFrame(items))


if __name__=='__main__':
    run()
