"""Decompose alignment along companion axes and compare apertures on paired hosts."""
import numpy as np
import pandas as pd
from .crowding import neighbors,classes,weights
from .photons import read
from .measure import read_sample
from .higher_analysis import data
from .response_ratio import signal
from .inference import group_sum,ratio_se,block_draws,weight,random_sign_p
from .ratios import estimate
from .fetch import ROOT


def companion(p,n):
    inside=p[p.r<=1.3]
    count=np.bincount(inside.i.values,minlength=n)
    nearest=inside.sort_values('r').drop_duplicates('i').set_index('i').reindex(np.arange(n))
    return count,nearest


def across_sizes(a,groups,ww):
    profile=[signal(a,k) for k in ['compact','baseline','wide']]
    ok=np.logical_and.reduce([d.valid.values for d in profile])
    rows=[]
    for label in ['all','outside','isolated','inside','compatible','discordant','exclude_discordant']:
        sel=ok&groups[label]
        block=a.block.values[sel]
        for tag,w in ww.items():
            u=w[sel]
            fields=[]
            family=[]
            for p in profile:
                x=p.N.values.real[sel]
                y=p.D.values[sel]
                fields.extend([u*x,u*y])
                family.append(estimate(x,y,u,block))
            mat=group_sum(np.column_stack(fields),block)
            bootstrap=block_draws(mat,draws=19999,seed=49148,sign=False)
            draws=bootstrap[:,::2]/bootstrap[:,1::2]
            # Ordered differences use the same sky blocks and the same hosts.
            delta=draws[:,2]-draws[:,0]
            row=dict(group=label,weight=tag,n=sel.sum(),difference=family[2]['alpha']-family[0]['alpha'],
                     diff_low=np.quantile(delta,.025),diff_high=np.quantile(delta,.975),
                     bad_den_fraction=np.mean((bootstrap[:,1::2]<=0).any(axis=1)))
            for name,d in zip(['compact','base','wide'],family):
                for k in ['alpha','se','set95','left','right','den','den_se']:
                    row[name+'_'+k]=d[k]
            rows.append(row)
    result=pd.DataFrame(rows)
    result.to_csv(ROOT/'results/aperture_comparison.csv',index=False,float_format='%.10g')
    return result


def products(a,p,groups,variant='baseline',key='y'):
    b,X,A,L,Y=data(a,variant,key)
    count,near=companion(p,len(a))
    ph=near.phi.values[b.index]
    number=count[b.index]
    # For the primary projection use one other catalog detection, whether or not
    # there are additional objects beyond the aperture.
    unique=number==1
    pairsets={'single':unique,'multiple':number>=2,'any':number>=1}
    for name in ['compatible','discordant']:
        pairsets[name]=unique&groups[name][b.index]
    countw=weight(b)
    conditional=countw*b.CTS500.values/read(a,variant).n_used.values[b.index]
    rows=[]
    for name,sel in pairsets.items():
        for label,wt in [('catalog',countw),('conditional',conditional)]:
            w=wt[sel]
            block=b.block.values[sel]
            for j in range(4):
                rot=np.exp(-1j*(j+1)*ph[sel])
                x=X[sel,j]*rot
                y=Y[sel,j]*rot
                out=dict(group=name,m=j+1,weight=label,n=sel.sum(),variant=variant,key=key)
                for field,z in [('parallel',x.real*y.real),('perp',x.imag*y.imag),
                                ('sum',(x.conj()*y).real),('difference',(x*y).real),
                                ('x_aligned',x.real),('y_aligned',y.real),('x_null',x.imag),('y_null',y.imag)]:
                    out[field],out[field+'_se']=ratio_se(w*z,w,block)
                    if variant=='baseline' and key=='y' and field in ('parallel','perp','difference'):
                        out[field+'_p']=random_sign_p(group_sum(w*z,block),19999,60193)
                rows.append(out)
    return pd.DataFrame(rows)


def main():
    a=read_sample()
    p=neighbors(a)
    groups=classes(a,p)
    sizes=across_sizes(a,groups,weights(a,read(a)))
    print(sizes[['group','weight','n','compact_alpha','base_alpha','wide_alpha','difference','diff_low','diff_high','bad_den_fraction']].round(4).to_string(index=False),flush=True)
    rows=[]
    for variant,key in [('baseline','y'),('baseline','cib4'),('baseline','tsznull'),('larger_mask','y')]:
        rows.append(products(a,p,groups,variant,key))
    t=pd.concat(rows,ignore_index=True)
    t.to_csv(ROOT/'results/companion_axes.csv',index=False,float_format='%.10g')
    print(t[(t.key=='y')&(t.variant=='baseline')&(t.group=='single')][
        ['weight','n','m','parallel','parallel_se','perp','perp_se','difference_p']].round(7).to_string(index=False))


if __name__=='__main__':
    main()
