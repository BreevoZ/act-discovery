"""V5. Verify the joint derivative by refitting after changing an actual geographic weight."""
import numpy as np
import pandas as pd
from .tomo_analysis import read,prepared,calibrations,predict,TARGETS,sample,OUT
from .tomo_fit import folds,weights
from .matched_literal import direct_pairs
from .matched_maps import load,table
from .balance import build


def main():
    a,b,u=read()
    X,y,good,fit,diff=prepared(a,u)
    n=len(a)
    cal=calibrations(u,X,y,False,fit,diff)
    rows=[]
    for label in TARGETS:
        k=sample(a,label)
        sub=a[k].reset_index(drop=True)
        C=u.block.values[:n][k]
        x=X[:n][k]
        z=y[:n][k]
        fold=folds(C)
        pos=direct_pairs(sub.assign(mass=sub.logM.values))
        d=build(sub,'logM',positions=pos)
        q=predict(cal,d,sub,x,z)
        indices=[q.index(key) for key in ['actual','predicted','residual']]
        chosen=np.unique(np.concatenate([np.argmax(abs(h[:,indices]),axis=0)
                                         for h in [q.direct,q.learned,q.scores]]))
        for j in chosen:
            shift=.0005
            region=q.blocks[j]
            def value(delta):
                beta=cal.refit(delta*(cal.blocks==region))
                i,g,w=pos
                changed=build(sub,'logM',positions=(i,g,w*(1.+delta*(C[i]==region))))
                forecast=(x*beta[fold]).sum(axis=1)
                return weights(changed)@np.column_stack([z,forecast,z-forecast])
            slope=(value(shift)-value(-shift))/(2.*shift)
            rel=abs(slope-q.scores[j,indices])/q.se()[indices]
            assert rel.max()<1.e-6
            for h,l in enumerate(indices):
                rows.append(dict(cohort=label,cell=region,quantity=q.names[l],change=shift,
                    finite=slope[h],analytic=q.scores[j,l],direct=q.direct[j,l],
                    calibration=q.learned[j,l],absolute_se_error=rel[h]))
        print(label,len(chosen),'refits checked',flush=True)
    pd.DataFrame(rows).to_csv(OUT/'tomo_derivatives.csv',index=False,float_format='%.12g')
    sample_checks=[]
    for name,typ in [('main',0),('early_spec',1)]:
        h,g=load(name,keys=['baseline'])
        k=a.test.values&(a.spec.values==typ)&a.id.isin(h.id).values
        ix=pd.Index(h.id).get_indexer(a.id.values[k])
        assert ix.min()>=0
        error=y[:n][k]-g['baseline_long_beam'][ix]
        assert abs(error).max()<5.e-10
        sample_checks.append(dict(name=name,n=k.sum(),maximum_error=abs(error).max()))
    pd.DataFrame(sample_checks).to_csv(OUT/'tomo_verify.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    main()
