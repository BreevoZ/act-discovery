"""Z16c. Separate-sky sign prediction with actual random coverage in each arm."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import local_pair_stats as s,quartet_stats as qs
from .compact import write_csv
from .inference import holm

p,f,cm,l,u=s.p,s.f,s.cm,s.l,s.u
ARMS=[('high','north'),('low','act'),('low','north')]
SIGN=f.CORE[:3]
MARK=f.CORE[3:]
SEED=352826


def subsample(t,ok):
    """Hold the full-sample velocity marginal, vary the angular and score support."""
    def select(x):
        return np.einsum('b,b...->b...',ok,x)
    return f.Angular(t.block,select(t.pairs),select(t.angular),select(t.count))


def tables():
    return {key:[] for key in ['values','geography','counts','regions','fraction']}


def group_rows(out,tag,place,name,ref,pair,query,nums,o,ok):
    fields=SIGN if place=='north' else SIGN+MARK
    meta=dict(tag=tag,place=place,partition=name,reference=ref)
    for band in p.BANDS+['near_minus_far']:
        arms=[]
        for k,kind in enumerate(['global','local']):
            tab=pair[k]
            est=tab[band].subset(fields) if band in tab else p.difference(tab['near'],tab['far'],fields)
            arms.append(est)
            key=dict(**meta,band=band,kind=kind)
            if band in p.BANDS:
                out['fraction'].append(p.fraction(est,key))
            sign={}
            if name=='main' and kind=='local' and ref=='survey' and band in p.BANDS:
                ws=nums[band]
                z=est.subset(['res_sign']+(['res_pressure'] if place=='act' else []))
                # Null influence of the unnormalized sum, including the shared marginal.
                raw=z.score+z.value*ws[:,None]/ws.sum()
                sign=dict(zip(z.names,qs.signs(raw,SEED)))
                np.testing.assert_allclose(raw.sum(axis=0),z.value,atol=1.e-10)
                for j,b in enumerate(est.block):
                    record=dict(**key,block=b,n=o.hist[j,0].sum(),W=ws[j],eligible=int(ok[j]),
                              min_bin=query.half[j,0].min(),left=query.centers[j,0,0],
                              right=query.centers[j,0,1])
                    for ix,field in enumerate(est.names):
                        record['score_'+field]=est.score[j,ix]
                        record['fixed_drop_'+field]=est.deleted[j,ix]
                    out['regions'].append(record)
            for row in cm.describe(est,key):
                out['values'].append(dict(**row,sign_p=sign.get(row['quantity'],np.nan)))
            if ref=='survey' and name=='main':
                out['geography'].extend(cm.describe(est,key,True))
        change=p.difference(arms[1],arms[0],['pred_sign']+(['pred_pressure'] if place=='act' else []))
        out['values'].extend(cm.describe(change,dict(**meta,band=band,kind='local_minus_global')))


def run_arm(out,tag,place):
    data=p.load(tag,place)
    o=p.observed(data,tag=tag)
    parts=l.divide(data,o,place)
    refs=l.reference(o,data[-1])
    full=p.fits(o,data[-1],which=['survey','unit','angles'])
    for name,part in parts.items():
        if name!='main' and tag!='high':
            continue
        z=s.local_cache(o,refs,part,tag,place)
        for j,ref in enumerate(l.LAYERS):
            ok=z['valid'][:,j]
            a=l.restrict(o,(data[1],data[0].block.values),ok)
            t=subsample(refs[j],ok)
            member=a.hist[ok,0].sum()
            den=np.stack([t.pairs[p.group(a)==h].sum(axis=0) for h in [0,1]])
            enough=member>=len(data[0])*.5 and (den>0.).all()
            num={}
            local={}
            base={}
            for i,band in enumerate(p.BANDS):
                n=a.total[:,i]
                num[band]=n[:,0]
                out['counts'].append(dict(tag=tag,place=place,partition=name,reference=ref,band=band,
                  available=int(enough),spectra=len(data[0]),retained=member,regions=len(ok),
                  used=ok.sum(),pairs=a.sky.pairs.sum(),quartets=a.sky.count.sum(),W=num[band].sum(),
                  peak=num[band].max()/num[band].sum(),exact_W=n[:,6].sum(),exact_U=n[:,7].sum(),
                  min_bin=part.half[ok,j].min(),randoms=data[-1]['depth'][:,:,1].sum()))
                if enough:
                    local[band]=u.estimate(a,i,z['pred'][:,j,i],z['gradient'][j,i])
                    if ok.all():
                        base[band]=full[ref if ref!='pooled' else 'survey',band]
                    else:
                        base[band]=f.fit(a,p.group(a),i,{ref:t})[ref]
                    np.testing.assert_allclose(local[band].subset(['sign','pressure']).value,
                              base[band].subset(['sign','pressure']).value,atol=1.e-12)
            if enough:
                group_rows(out,tag,place,name,ref,[base,local],part,num,a,ok)
    print('finished',tag,place,flush=True)


def decisions(v):
    v=v.copy()
    sel=(v.reference=='survey')&(v.kind=='local')&(v.partition=='main')
    goal=sel&(v.band=='near')&(v.quantity=='res_sign')
    pressure=sel&(v.quantity=='res_pressure')&v.band.isin(p.BANDS)
    v['family']='diagnostic'
    for name,mask,count in [('north',goal&(v.tag=='high'),1),
                            ('low',goal&(v.tag=='low'),2),('pressure',pressure,2)]:
        if mask.sum()>count:
            raise ValueError('family size')
        if mask.any():
            x=v.loc[mask]
            tail=student.sf(x.t,x.df) if name!='pressure' else x.p.to_numpy()
            pad=np.r_[tail,np.ones(count-len(tail))]
            v.loc[mask,'family']=name
            v.loc[mask,'tail']=tail
            v.loc[mask,'adjusted']=holm(pad)[:len(tail)]
    return v


def compare(v):
    a=pd.read_csv(p.d.OUT/'local_pair_values.csv').assign(place='act',tag='high')
    w=pd.concat([v,a],ignore_index=True)
    w=w.loc[(w.partition=='main')&(w.kind=='local')&w.quantity.isin(SIGN)]
    key=['reference','tag','band','quantity']
    tab=key+['value','se','df']
    comp=w.loc[w.place=='north',tab].merge(w.loc[w.place=='act',tab],on=key,
           validate='one_to_one',suffixes=('_north','_act'))
    d=comp
    d['delta']=d.value_north-d.value_act
    d['se']=np.hypot(d.se_north,d.se_act)
    d['df']=d.se**4/(d.se_north**4/d.df_north+d.se_act**4/d.df_act)
    d['p']=2.*student.sf(abs(d.delta)/d.se,d.df)
    return d


def run():
    out=tables()
    for tag,place in ARMS:
        run_arm(out,tag,place)
    v=decisions(pd.DataFrame(out['values']))
    out['values']=v
    out['comparison']=compare(v)
    print(v.loc[v.family!='diagnostic',['tag','place','band','quantity','value','se','t',
                      'adjusted','sign_p']].to_string(index=False))
    for name,t in out.items():
        write_csv(p.d.OUT/f'pair_transfer_{name}.csv',pd.DataFrame(t))


if __name__=='__main__':
    run()
