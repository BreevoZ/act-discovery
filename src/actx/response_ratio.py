"""Protocol D. Poisson-corrected X-ray shape versus y, including denominator diagnostics."""
import argparse
import numpy as np
import pandas as pd
from .fetch import ROOT,DERIVED
from .measure import read_sample,load,sky_blocks
from .aperture import y_moments,H
from .ellipticity import beam_sigma
from .photons import read,moments,CONFIG
from .paired import usable
from .inference import weight,phase,ratio_se
from .ratios import estimate
from .empirical import MODELS


def signal(a,variant='baseline',key='y',hew=.5,yscale=1.,emp=None):
    """All per-cluster products, before any divisions. Preserve index for pairing."""
    tab=read(a,variant)
    ok=tab.reason=='ok'
    conf=CONFIG[variant]
    h=conf.get('h',H)
    if 'center' in conf:
        center=conf['center']
        assert key=='y'
        key='y_'+center
        ok&=usable(a,center)
    c=load(key,a)
    s=beam_sigma(a,interp=key!='y_cubic')*yscale
    y,v=y_moments(a,c,h=h,sigma=s)
    x,u,A,B=moments(tab,a,hew=hew)
    if emp:
        assert variant=='baseline'
        q=pd.read_csv(DERIVED/'empirical.csv',float_precision='round_trip').set_index('index')
        assert np.array_equal(a.loc[q.index].DETUID,q.DETUID)
        q=q.reindex(a.index)
        ok&=(q.valid==True)
        u=tab.m2.values+q[emp+'_u'].values
        self_term=(tab.bias20.values-1j*tab.bias21.values)+(q[emp+'_br'].values+1j*q[emp+'_bi'].values)
        B=u*x.conj()-self_term
    out=pd.DataFrame(dict(valid=ok,x=x,rx=u,y=y,ry=v,A=A,B=B,N=y*B,D=v*A,
                          Nraw=y*u*x.conj(),Draw=v*abs(x)**2),index=a.index)
    return out


def infer(a,d,idx,label,custom_weight=None,block=None,full=False,naive=False):
    good=d.valid.values & np.asarray(idx,dtype=bool)
    b=a.loc[good]
    s=d.loc[good]
    w=weight(b) if custom_weight is None else np.asarray(custom_weight)[good]
    blocks=b.block.values if block is None else block[good]
    n=s.Nraw.values if naive else s.N.values
    den=s.Draw.values if naive else s.D.values
    info=estimate(n.real,den,w,blocks,draws=29999 if full else 2999,test=full)
    info['cross'],info['cross_se']=ratio_se(w*n.imag,w*den,blocks)
    info['cross_num'],info['cross_num_se']=ratio_se(w*n.imag,w,blocks)
    p=phase(b,'ELLIPTICITY')
    for name,num,resp in [('catalog_x',s.x.values,s.rx.values),('catalog_y',s.y.values,s.ry.values)]:
        info[name],info[name+'_se']=ratio_se(w*(num*p.conj()).real,w*resp,blocks)
    info['A'],info['A_se']=ratio_se(w*s.A.values,w,blocks)
    info['Araw']=np.average(abs(s.x.values)**2,weights=w)
    info['neg_A']=np.mean(s.A.values<0)
    return dict(variant=label,**info)


def selections(a,t):
    groups=[]
    for key,w in t.groupby('reason'):
        b=a.loc[w.index]
        groups.append(dict(reason=key,n=len(w),z=b.BEST_Z.median(),theta=b.theta.median(),
                           counts=b.CTS500.median(),mass=b.M500.median(),exposure=b.EXP.median(),
                           coverage=w.mean_coverage.median()))
    pd.DataFrame(groups).to_csv(ROOT/'results/photon_coverage.csv',index=False,float_format='%.10g')


def random_split(a,d):
    ok=d.valid.values
    b=a.loc[ok]
    q=d.loc[ok]
    z=np.load(DERIVED/'photon_splits.npz')
    assert np.array_equal(z['detuid'],b.DETUID)
    w=weight(b)
    num=w@(q.y.values[:,None]*z['B'])
    den=w@(q.ry.values[:,None]*z['A'])
    exact=(w@q.N.values)/(w@q.D.values)
    t=pd.DataFrame(dict(real=num.real,imag=num.imag,den=den,alpha=num.real/den,
                        cross=num.imag/den,exact=exact.real,exact_cross=exact.imag))
    t.to_csv(ROOT/'results/photon_splits.csv',index=False,float_format='%.10g')
    print('Ratio of split averages',num.mean()/den.mean(),'factorial',exact,flush=True)


def influence(a,d):
    good=d.valid.values
    b=a.loc[good]
    s=d.loc[good]
    w=weight(b)
    numerator=w*s.N.values.real
    denominator=w*s.D.values
    alpha=numerator.sum()/denominator.sum()
    remove=(numerator.sum()-numerator)/(denominator.sum()-denominator)
    tab=b[['DETUID','NAME','BEST_Z','theta','block','CTS500','M500']].copy()
    tab['without']=remove
    tab['diff']=alpha-remove
    tab['num']=numerator/numerator.sum()
    tab['den']=denominator/denominator.sum()
    tab=tab.loc[tab['diff'].abs().sort_values(ascending=False).index]
    tab.head(25).to_csv(ROOT/'results/photon_influence.csv',index=False,float_format='%.10g')
    return tab.index


def main(core=False):
    a=read_sample()
    tab=read(a)
    selections(a,tab)
    base=signal(a)
    all_obj=np.ones(len(a),bool)
    rows=[infer(a,base,all_obj,'baseline',full=True),infer(a,base,all_obj,'same_photon',naive=True)]
    print(rows[0],flush=True)
    ranks=influence(a,base)
    common=pd.read_csv(DERIVED/'crossmatch.csv')
    assert np.array_equal(a.DETUID,common.DETUID)
    w=weight(a)
    for name,idx in [('unmasked',tab.n_masked==0),('no_points',tab.n_points==0),
                     ('nearly_complete',tab.mean_coverage>.97),('low_variance',tab.var_x<1.1),
                     ('z_low',a.BEST_Z<.2),('z_high',a.BEST_Z>=.2),('resolved',a.theta>=5),
                     ('small',a.theta<5),('bright',a.CTS500>=200),('faint',a.CTS500<200),
                     ('cts_over_100',a.CTS500>=100),('cts_under_100',a.CTS500<100),
                     ('no_act_match',~common.near_ACT),('act_match',common.near_ACT),
                     ('isolated',common.isolated),('source_clean',common.inpaint_clean&common.source_clean_2r),
                     ('x_clean',(a.PCONT<.05)&(a.DET_LIKE_0>40)&(a.EXT_LIKE>6)),
                     ('dev',~a.holdout),('test',a.holdout)]:
        if np.sum(idx&base.valid)>=20:
            rows.append(infer(a,base,idx,name))
    for n in [1,5,10,20]:
        rows.append(infer(a,base,~a.index.isin(ranks[:n]),'remove_'+str(n)))
    for g in [3,10,16,24]:
        block=sky_blocks(a.RA_XFIT.values,a.DEC_XFIT.values,width=g)
        rows.append(infer(a,base,all_obj,'block_'+str(g),block=block))
    for name,ww in [('equal',np.ones(len(a))),('upweight_bright',w**2),('downweight_bright',1/w),
                    ('no_count_den',np.ones(len(a))*(a.CTS500.values/100)**2)]:
        rows.append(infer(a,base,all_obj,name,custom_weight=ww))
    for name in ('y4','cib','cib2','cib4','y_cubic'):
        rows.append(infer(a,signal(a,key=name),all_obj,name))
    for hew in [0.,.4,.6,.8]:
        rows.append(infer(a,signal(a,hew=hew),all_obj,'hew_'+str(hew)))
    for f in [.90,1.10]:
        rows.append(infer(a,signal(a,yscale=f),all_obj,'y_width_'+str(f)))
    if not core:
        for name in CONFIG:
            if name=='baseline':
                continue
            alt=signal(a,name)
            rows.append(infer(a,alt,all_obj,name))
            rows.append(infer(a,base,alt.valid,'base_for_'+name))
            rows.append(infer(a,alt,base.valid,'paired_'+name))
        for name in MODELS:
            emp=signal(a,emp=name)
            rows.append(infer(a,emp,all_obj,'emp_'+name))
            rows.append(infer(a,base,emp.valid,'base_for_emp_'+name))
            rows.append(infer(a,signal(a,emp=name,key='y4'),all_obj,'emp_'+name+'_y4'))
        random_split(a,base)
    out=pd.DataFrame(rows)
    out.to_csv((DERIVED if core else ROOT/'results')/'response_ratio.csv',index=False,float_format='%.10g')
    print(out[['variant','n','alpha','se','cross','cross_se','den','den_se','set95']].round(5).to_string(index=False))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--core',action='store_true')
    main(p.parse_args().core)
