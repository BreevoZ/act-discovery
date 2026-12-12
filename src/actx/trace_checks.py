"""V3. Survey and redshift checks for DESI projected-neighbor count contrasts."""
import numpy as np
import pandas as pd
from astropy.coordinates import angular_separation
from .lensing import mask_values
from .member_local import locality
from .trace_analysis import SAMPLES,table,load,mask,basic,prepare,OUT
from .matched_literal import direct_pairs
from .matched_rank import Contrast
from .balance import build
from .geometry import ARCMIN

TARGETS=['inner_near','inner_separated','outer_near','outer_separated',
         'field_near','field_separated','field_separated_front','field_separated_behind',
         'field_separated_back','field_remote','field_tail','far_separated']


def mark(x,ratio):
    return prepare(x,ratio,rings=['inner','outer','field','far'],
                   windows=['near','separated','remote','tail'])[TARGETS]


def refine(a,version,flag):
    origin=flag.copy()
    use=origin
    extra=None
    gate=None
    if version=='N6_7':
        use=origin&(a.Ngal<=7).values
    elif version=='N8plus':
        use=origin&(a.Ngal>=8).values
    elif version=='above':
        use=origin&(a.z>.70).values
    elif version=='below':
        use=origin&(a.z<=.70).values
    elif version=='larger':
        use=origin&(a.mass>=1.).values
    elif version=='smaller':
        use=origin&(a.mass<1.).values
    elif version=='only_i':
        use=origin&(a.source==1).values
    elif version=='no_i':
        use=origin&(a.source==2).values
    elif version=='north':
        use=origin&(a.dec>=20.).values
    elif version=='south':
        use=origin&(a.dec<20.).values
    elif version=='ACT':
        use=origin&a.sky.values
    elif version=='not_ACT':
        use=origin&~a.sky.values
    elif version=='good':
        use=origin&(a.guard8>=.8).values&(a.guard30>=.85).values
    elif version=='exact':
        use=origin&(a.d1<.25).values&a['match'].values
    elif version=='agreement':
        use=origin&(a.abs_dz<.005).values&a['match'].values
    elif version=='unmatched':
        use=origin&(~a['match']).values
    elif version=='guard':
        extra=['guard8','guard30']
    elif version=='error':
        extra=['ref','dz','abs_dz','large_dz']
    elif version=='central':
        extra=['w1mag','zmag']
    elif version=='logR':
        extra=['logR']
    elif version=='zswap':
        extra=['wh','abs_dz']
    elif version not in ['base','local3','local2','local1','far_only','z_close','dual_z','narrow','raw']:
        raise ValueError('Unknown check')
    q=a[use].copy().reset_index(drop=True)
    if len(q)<1500:
        return None
    pos=None
    if version=='zswap':
        q['wh']=q.z.values
        q['z']=q.ref.values
    if version in ['zswap','dual_z','local3','local2','local1','narrow']:
        if version in ['zswap','dual_z']:
            key=np.floor(q.ref.values/.02+1.e-10).astype(int)
            if version=='dual_z':
                key+=1000*(np.rint(q.z.values*10000).astype(int)//200)
        elif version=='narrow':
            key=np.rint(q.z.values*10000).astype(int)//50
        else:
            pieces={'local1':6,'local2':3,'local3':2}[version]
            key,_=locality(q.ra.values,q.dec.values,pieces)
        # Keep imaging coverage and the new group. The nominal control remains unchanged in q.
        code=q.source.values+10*key
        z=np.zeros(len(q)) if version=='zswap' else q.z.values
        pos=direct_pairs(q.assign(source=code,z=z,mass=q.logM.values))
    if version=='far_only':
        ra,dec=np.deg2rad(q.ra.values),np.deg2rad(q.dec.values)
        def gate(i,j):
            return angular_separation(ra[i],dec[i],ra[j],dec[j])>60.*ARCMIN
    if version=='z_close':
        def gate(i,j):
            return abs(q.z.values[i]-q.z.values[j])<=.002+1.e-10
    return use,q,extra,gate,pos


def evaluate(a,flag,versions,outcome,tag,base='best',choice=1):
    for v in versions:
        variation=refine(a,v,flag)
        if variation is None:
            print('small',tag,v,flush=True)
            continue
        k,q,extra,gate,pos=variation
        y=outcome[k].reset_index(drop=True)
        y['m']=q.logM.values
        y['B']=q.bcg.values
        y['dz_ref']=np.where(np.isfinite(q.ref),q.ref,q.z)
        if v=='raw':
            d=Contrast(q,key='logM')
        else:
            d=build(q,'logM',extra=extra,positions=pos,restriction=gate)
        f=d.evaluate(y)
        row=dict(cohort=tag,variation=v,base=base,weight=choice,n=len(q),pairs=d.meta['pairs'],
                 blocks=len(f.block),dlogM=f.mean[-3],dB=f.mean[-2],dref=f.mean[-1],
                 max_cell=f.totals.max())
        for key in TARGETS:
            j=f.names.index(key)
            row[key]=f.mean[j]
            row[key+'_se']=f.se[j]
        print(tag,v,base,choice,round(row['field_separated'],3),round(row['field_separated_se'],3),flush=True)
        yield row


def parents(a,tag):
    if tag in SAMPLES:
        return mask(a,tag)
    if tag=='all_photo':
        return (a.spec==0).values&basic(a)&a.z.between(.48,1.).values
    if tag=='no_spectrum':
        return parents(a,'all_photo')&~a['match'].values
    raise ValueError('Unknown target type')


def main():
    a=table()
    a['sky']=mask_values('baseline',a.ra.values,a.dec.values)[0]>.99
    a['dz']=(a.z-a.ref)/(1.+a.ref)
    a['abs_dz']=abs(a.dz)
    a['large_dz']=(a.abs_dz>=.01).astype(float)
    rows=[]
    for base,choice in [('best',1),('best',0),('best',3),('best',4),('wh',1)]:
        x,ratio=load(a,base,choice)
        y=mark(x,ratio)
        del x
        targets=SAMPLES if base=='best' else ['photo','all_photo','no_spectrum']
        for tag in targets:
            variants=['base','raw']
            if base=='best' and choice==1:
                variants+=['N6_7','N8plus','above','below','larger','smaller','only_i','no_i',
                         'north','south','ACT','not_ACT','good','guard','central','logR',
                         'exact','agreement','far_only','z_close','narrow','local3','local2','local1']
                variants+=['unmatched'] if tag=='spec' else ['error','zswap','dual_z']
            if tag=='no_spectrum':
                variants+=['good','local2','north','south','above','below']
            rows+=list(evaluate(a,parents(a,tag),variants,y,tag,base,choice))
    result=pd.DataFrame(rows)
    result.to_csv(OUT/'trace_checks.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
