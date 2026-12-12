"""Correlated sensitivity contrasts, sky influence and optical environment for the midpoint test."""
import numpy as np
import pandas as pd
from .bridge_stats import stats,scores,group_sum,sky_blocks
from .bridge_measure import load,pairs,MAPS
from .bridge_neighbors import read
from .fetch import ROOT,DERIVED


def products(p,v):
    rows=[]
    stack=[]
    names=[]
    for factor in [2.,1.5,1.]:
        for key in (MAPS if factor==2. else ['cib4','y4']):
            data=load(p,key,factor)
            for number,name in enumerate(['signal','odd','positive','negative']):
                part=data[:,:,number]
                tab,s=stats(p,part)
                tab=tab.assign(key=key,factor=factor,channel=name)
                if key!='tsznull':
                    diff=stats(p,part-v[:,:,number])[0]
                    tab['paired_change']=diff.difference
                    tab['change_se']=diff.se
                rows.append(tab)
                if key=='cib4' and name=='signal':
                    stack.append(s['score'])
                    names.extend([f'h{factor}_p{i+1}' for i in range(3)])
    z=group_sum(np.column_stack(stack),s['block'])
    cov=z.T@z*len(z)/(len(z)-1)
    pd.DataFrame(cov,columns=names,index=names).to_csv(ROOT/'results/bridge_covariance.csv',float_format='%.10g')
    result=pd.concat(rows)
    result.to_csv(ROOT/'results/bridge_maps.csv',index=False,float_format='%.10g')
    return result


def subgroup(p,v,tags):
    near3=tags.near.values
    flags={
        'clear_ACT_center':tags.act_mid.values>=.25,
        'ACT_center':tags.act_mid.values<.25,
        'no_bright_ACT':tags.act_max.values<10.,
        'no_ACT':tags.act_max.values==0.,
        'no_heavy_center':tags.heavy.values>=.25,
        'inpaint':tags.inpaint,
        'sources':tags.sources,
        'both_masks':tags.inpaint&tags.sources,
        'no_central_WH':tags['any']>=.25,
        'no_near_center':near3>=.25,
        'near_center':near3<.25,
        'no_near_spine':tags.near_spine==0,
        'no_spec_center':tags.near_spec>=.25,
        'no_near_extended':near3>=.40,
        'no_offaxis':tags.near_off==0,
        'disjoint':tags.disjoint,
        'one_only':tags.degree==1,
        'few_repeats':tags.degree<=3,
        'sep_under12':p.sep<12.,'sep_12_18':p.sep.between(12.,18.,inclusive='left'),'sep_over18':p.sep>=18.,
        'low_z':p.z<.3,'middle_z':p.z.between(.3,.5,inclusive='left'),'high_z':p.z>=.5,
        'mass_ratio':p.massa<2*p.massb,
        'both_m1':p.massb>=1.,'both_m1.5':p.massb>=1.5,
        'one_m2':p.massa>=2.,'neither_m2':p.massa<2.,
        'a_south':p.dec<0.,'a_north':p.dec>=0.,
        'axis_ew':np.cos(2*p.phi)>=0,'axis_ns':np.cos(2*p.phi)<0,
    }
    variants={'primary':{},'equal':dict(equal=True),'unmatched':dict(method='none'),
              'dense':dict(method='dense'),'degree_weight':dict(custom=np.ones(len(tags))/np.maximum(tags.degree.values,1)),
              'block3':dict(width=3.),'block10':dict(width=10.),'block16':dict(width=16.),
              'block24':dict(width=24.),'offset3':dict(offset=3.),'offset5':dict(width=10.,offset=5.),
              'v_under750':dict(upper=750.),'v_750_1500':dict(lower=750.),
              'v_1500_3000':dict(lower=1500.,upper=3000.),'v_3000_6000':dict(lower=3000.,upper=6000.),
              'closer_control':dict(side=(3000.,6000.)),'first_side':dict(side=(6000.,9000.)),
              'last_side':dict(side=(9000.,12000.)),
              'eta_1_2':dict(eta=(1.,2.)),'eta_2_3':dict(eta=(2.,3.)),
              'eta_3_4':dict(eta=(3.,4.)),'eta_4_5':dict(eta=(4.,5.)),
              'eta_5_6':dict(eta=(5.,6.)),'eta_all':dict(eta=(1.,6.))}
    variants.update({k:dict(sel=sel) for k,sel in flags.items()})
    rows=[]
    keep=None
    for name,kw in variants.items():
        df,s=stats(p,v[:,:,0],name,**kw)
        c=np.zeros((len(p),3))
        c[s['keep']]=s['score']
        if keep is None:
            keep=c.copy()
            base=df.difference.values
        df['change']=df.difference.values-base
        block=group_sum(c-keep,p.block.values)
        df['change_se']=np.sqrt(np.sum(block**2,axis=0)*len(block)/(len(block)-1))
        rows.append(df)
    out=pd.concat(rows)
    out.to_csv(ROOT/'results/bridge_sensitivity.csv',index=False,float_format='%.10g')
    return out


def split_effects(theta):
    """Symmetric decomposition of two weighted means by third-object presence."""
    # Each side has (fraction, sum when present, sum when absent).
    t=theta.reshape(2,3)
    u,a,b=t.T
    m=a/u
    n=b/(1-u)
    occ=(u[0]-u[1])*(m.mean()-n.mean())
    within=u.mean()*(m[0]-m[1])+(1-u.mean())*(n[0]-n[1])
    total=a[0]+b[0]-a[1]-b[1]
    np.testing.assert_allclose(occ+within,total,atol=1.e-10)
    return np.r_[u,m,n,total,a[0]-a[1],b[0]-b[1],occ,within]


def occupancy(p,v,tags):
    _,s=stats(p,v[:,:,0])
    keep=s['keep']
    h=tags[keep]
    use=s['near']
    rows=[]
    names=['share_near','share_far','occupied_near','occupied_far','clear_near','clear_far','total',
           'from_occupied','from_clear','occupancy','within']
    conds=dict(wh=h['any']<.25,wh_heavy=h.heavy<.25,near=h.near<.25,near_heavy=h.near_heavy<.25,
               near_spec=h.near_spec<.25,near_spine=h.near_spine>0,background=h.background<.25,act=h.act_mid<.25)
    for label,sel in conds.items():
        for j in range(3):
            y=v[keep,j,0]
            M=np.c_[sel,y*sel,y*(~sel)]
            X=np.c_[M*use[:,None],-M*(~use)[:,None]]
            estimate,_,_,_,influence=scores(s['cell'],use,s['w'],X)
            val=split_effects(estimate)
            jac=[]
            for step in np.eye(len(estimate))*1.e-7:
                jac.append((split_effects(estimate+step)-split_effects(estimate-step))/2.e-7)
            z=group_sum(influence@np.asarray(jac),s['block'])
            se=np.sqrt(np.sum(z**2,axis=0)*len(z)/(len(z)-1))
            row=dict(third=label,order=j+1)
            for tag,x,e in zip(names,val,se):
                row[tag]=x
                row[tag+'_se']=e
            rows.append(row)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/bridge_decomposition.csv',index=False,float_format='%.10g')
    return out


def geometry(p,tags):
    cols=['any','heavy','near','near_spec','near_heavy','background']
    rows=[]
    for stop in cols:
        u=tags[stop+'_spine'].values
        v=tags[stop+'_off'].values
        d=stats(p,np.c_[u,v,u-v],stop)[0]
        d['region']=['parallel','rotated','change']
        rows.append(d.drop(columns=['order']))
    summary=pd.concat(rows)
    summary.to_csv(ROOT/'results/bridge_thirds.csv',index=False,float_format='%.10g')
    return summary


def extremes(p,v,tags):
    _,s=stats(p,v[:,:,0])
    q=s['keep']
    b=p.loc[q,['ida','idb','ra','dec','z','dv','sep','eta','massa','massb','block']].copy()
    for k in ['act_mid','act_sig','act_z','near','near_spec','degree']:
        b[k]=tags.loc[q,k]
    b['weight']=s['weight']*np.where(s['near'],1.,-1.)
    ids=[]
    for j in range(3):
        b[f'value{j+1}']=v[q,j,0]
        b[f'score{j+1}']=s['score'][:,j]
        order=np.argsort(-abs(s['score'][:,j]))
        ids.extend(order[:20])
    sub=b.iloc[list(dict.fromkeys(ids))]
    sub.to_csv(ROOT/'results/bridge_influence.csv',index=False,float_format='%.10g')


def main():
    p=pairs()
    v=load(p)
    t=read(p)
    maps=products(p,v)
    print(maps[(maps.channel=='signal')&(maps.order==1)][['key','factor','difference','se','paired_change','change_se']].round(5).to_string(index=False),flush=True)
    s=subgroup(p,v,t)
    print(s[s.order==1][['variant','nnear','nfar','difference','se','change_se']].round(5).to_string(index=False),flush=True)
    r=occupancy(p,v,t)
    print(r[r.order==1][['third','share_near','share_far','from_occupied','from_clear','occupancy','within','within_se']].round(5).to_string(index=False))
    g=geometry(p,t)
    print(g[g.region=='change'][['variant','difference','se']].round(6).to_string(index=False))
    extremes(p,v,t)


if __name__=='__main__':
    main()
