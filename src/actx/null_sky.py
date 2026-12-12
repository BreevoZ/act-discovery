"""Pair-frame compact nulls on the singly occupied eRASS1–ACT apertures."""
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from .angular_null import noise_ratio,combine,compensate,ring_components
from .measure import read_sample,load
from .null_sim import primary
from .photons import CONFIG,measurement,read
from .fetch import ROOT,DERIVED
from .inference import weight,group_sum,ratio_se,block_draws,random_sign_p


def xray(item):
    i,b,conf=item
    meta,(idx,k,z,area,n,e,visible)=measurement(i,b,return_pixels=True,**conf)
    v=compensate(z.ravel()[idx],area.ravel()[idx])
    x=(b.EXP/b.CTS500)*(n.flat[idx].astype(float)/e.flat[idx].astype(float))@v
    angle=b.phi
    kc=combine(v,b.delta,angle)
    # Constant surface-brightness variance, conditional on the exposure and mask.
    var=area.ravel()[idx]*(b.EXP/e.flat[idx].astype(float))
    return x,(var@abs(kc)**2)/(var@abs(v[:,0])**2)


def estimands(x,y):
    return dict(x=x.real,x_orth=x.imag,y=y.real,y_orth=y.imag,
                parallel=x.real*y.real,perp=x.imag*y.imag,total=(x.conj()*y).real,
                cross=(x.conj()*y).imag,x_norm=abs(x)**2,y_norm=abs(y)**2)


def filters(X,Y,delta,phi):
    p=np.exp(-2j*phi)
    out={}
    out['reference']=estimands(X[:,0]*p,Y[:,0]*p)
    out['null']=estimands(combine(X,delta,phi),combine(Y,delta,phi))
    out['opposite']=estimands(combine(X,-delta,phi),combine(Y,-delta,phi))
    # Integrate the control over uniform directions. Express the result back in the
    # original pair frame, ensuring identical response for a pure quadrupole.
    q=np.arange(32)*np.pi/16
    randoms=[]
    for angle in q:
        rot=np.exp(2j*angle)
        randoms.append(estimands(rot*combine(X,delta,phi+angle),rot*combine(Y,delta,phi+angle)))
    out['random']={name:np.mean([t[name] for t in randoms],axis=0) for name in out['null']}
    # Paired differences retain the covariance even if the same sky structure is measured twice.
    for key in ['reference','opposite','random']:
        out['delta_'+key]={name:out['null'][name]-out[key][name] for name in out['null']}
    return out


def summarize(b,vals,label,variant,key):
    block=b.block.values
    w=weight(b)
    n=noise_ratio(b.delta.values)
    rows=[]
    for wt,u in [('penalty',w/n**2),('count',w)]:
        for method,fields in vals.items():
            row=dict(variant=variant,key=key,group=label,method='aimed' if method=='null' else method,weight=wt,
                     n=len(b),n_eff=u.sum()**2/(u@u),blocks=len(np.unique(block)))
            for name,field in fields.items():
                row[name],row[name+'_se']=ratio_se(u*field,u,block)
            detailed=(variant=='baseline' and key=='y' and label=='single')
            if detailed:
                names=['x','y','parallel','perp','total','cross']
                v=np.column_stack([fields[q] for q in names])
                s=group_sum(u[:,None]*np.c_[v,np.ones(len(v))],block)
                boot=block_draws(s,draws=19999,seed=18545,sign=False)
                leave=s.sum(axis=0)-s
                delta=boot[:,:-1]/boot[:,[-1]]
                loo=leave[:,:-1]/leave[:,[-1]]
                sign=random_sign_p(s[:,:-1],19999,25487)
                for j,name in enumerate(names):
                    row[name+'_p']=sign[j]
                    row[name+'_lo'],row[name+'_hi']=np.quantile(delta[:,j],[.025,.975])
                    row[name+'_min'],row[name+'_max']=loo[:,j].min(),loo[:,j].max()
            rows.append(row)
    return rows


def run(a,variant):
    b=primary(a,variant)
    args=[(i,row,CONFIG[variant]) for i,row in b.iterrows()]
    with ProcessPoolExecutor(max_workers=5) as pool:
        res=list(pool.map(xray,args,chunksize=4))
    X,var=map(np.asarray,zip(*res))
    rows=[]
    keys=['y']
    if variant=='baseline':
        keys+=['y4','cib4','cib','tsznull','y_cubic']
    base_index=read(a).reason=='ok'
    for key in keys:
        Y=ring_components(load(key,a)[b.index])
        fields=filters(X,Y,b.delta.values,b.phi.values)
        groups={'single':np.ones(len(b),bool)}
        if key=='y':
            groups.update(no_other=b.other.values==0,compatible=abs(b.dz.values)<.02,
                          discordant=abs(b.dz.values)>=.05,clear=b.masked.values<.003,
                          paired=base_index.values[b.index])
            if variant=='baseline':
                for nm in ['no_mask','larger_mask']:
                    groups['shared_'+nm]=(read(a,nm).reason.values[b.index]=='ok')
                controls=pd.read_csv(DERIVED/'null_trials.csv')
                t=controls[(controls.device=='x')&(controls.field=='moderate')].set_index('i').loc[b.index]
                b=b.copy()
                b['geom_variance']=var
                b['noise_ratio']=noise_ratio(b.delta.values)
                b['leakage']=abs(t.null+1j*t.null_orth)
                b['x_spectrum']=np.linalg.norm(X,axis=1)
                sub=b[['DETUID','NAME','companion_names','companion_id','block','BEST_Z','companion_z','delta',
                       'phi','other','masked','geom_variance','noise_ratio','leakage','x_spectrum']].copy()
                for nm in ['reference','null','opposite']:
                    for tag in ['x','y','parallel','perp','total']:
                        sub[nm+'_'+tag]=fields[nm][tag]
                wt=weight(b)/b.noise_ratio.values**2
                sub['weight']=wt/wt.sum()
                sub.to_csv(DERIVED/'null_pairs.csv',index=True)
                np.savez(DERIVED/'null_spins.npz',ix=b.index,detuid=np.array(b.DETUID,dtype=str),X=X,Y=Y)
                groups['leakage_lower90']=b.leakage.values<=b.leakage.quantile(.9)
                groups['large']=b.theta.values>=5.
        for g,j in groups.items():
            if j.sum()>=10:
                which={method:{name:v[j] for name,v in values.items()} for method,values in fields.items()}
                rows+=summarize(b.loc[j],which,g,variant,key)
    print(variant,len(b),'pixel variance cost',np.quantile(var,[.05,.5,.95]),flush=True)
    return rows


def main():
    a=read_sample()
    rows=[]
    for name in ['baseline','no_mask','larger_mask']:
        rows+=run(a,name)
    out=pd.DataFrame(rows)
    out.to_csv(ROOT/'results/null_sky.csv',index=False,float_format='%.10g')
    print(out[(out.group=='single')&(out.key=='y')&(out.variant=='baseline')][
        ['method','weight','n','x','x_se','y','y_se','parallel','parallel_se','perp','perp_se','total','total_se','total_p']
        ].round(7).to_string(index=False))


if __name__=='__main__':
    main()
