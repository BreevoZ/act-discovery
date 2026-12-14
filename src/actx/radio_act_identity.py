"""Z83b. Algebraic coupling of paired inversions to a direct radio comparison."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_act_inverse as a

m,b,q=a.m,a.b,a.q


def expanded(x,y,u,v):
    o=q.regression(x,y,u,v)
    return np.vstack([o.value,o.delete])


def identity(v,y,parent):
    q0=v.odd.values
    base=np.c_[q0,v.even,m.features(v.flux.values)[:,1:]]
    labels=np.c_[v.alpha*a.d.RATIO,v.alternate*a.RATIO]
    strata=a.cells(v)
    slopes=expanded(base,np.c_[y,labels,np.log(v.sumss_flux/v.radio)],strata,parent)
    total=slopes[:,:y.shape[1]]
    ratio=slopes[:,[-1]]
    np.testing.assert_allclose(ratio[:,0],slopes[:,-2]-slopes[:,-3],atol=1.e-10)
    result=dict(total=total,ratio=ratio+np.zeros_like(total))
    h=[]
    for j,name in enumerate(['843','887']):
        z=labels[:,j]
        response=expanded(np.column_stack([z,base]),y,strata,parent)
        conditional=expanded(np.column_stack([base,z]),y,strata,parent)
        if abs(response).min()<1.e-7:
            raise ArithmeticError('weak response')
        root=conditional/response
        bw=slopes[:,[j-3]]
        np.testing.assert_allclose(conditional,total-response*bw,atol=1.e-10)
        result['slope_'+name]=response
        result['radio_'+name]=-bw+np.zeros_like(total)
        result['linear_'+name]=root
        h.append(response)
    result['linear']=result['linear_843']-result['linear_887']
    result['remainder']=total*(1./h[0]-1./h[1])
    np.testing.assert_allclose(result['linear'],ratio+result['remainder'],atol=1.e-10)
    return result


def nonlinear(v,y,parent,case):
    cells=a.cells(v)
    z=np.array([expanded(a.design(v,g,case),y,cells,parent) for g in a.G])
    root=np.apply_along_axis(lambda k:a.roots(k)[1],0,z)
    for j in range(y.shape[1]):
        root[0,j]=a.solve(v,case,y,j,z[:,0,j])[2]
    return root


def run():
    v=a.triples(b.mask())
    y=v[b.TASKS].values
    earlier=pd.read_csv(a.d.o.ROOT/'results'/'radio_act_inverse_summary.csv')
    summary=[]
    deletes=[]
    for step in b.GRID:
        parent=a.s.region(v.ra.values,*step)
        ids=np.unique(parent)
        k=len(ids)
        meta=dict(n=len(v),width=step[0],offset=step[1],regions=k)
        z=identity(v,y,parent)
        for name,case in [('843','triple'),('887','racs')]:
            w=nonlinear(v,y,parent,case)
            known=earlier[earlier['case']==case].set_index('term').loc[b.TASKS,'root'].values
            np.testing.assert_allclose(w[0],known,atol=1.e-10)
            z['flex_'+name]=w
        z['flex']=z['flex_843']-z['flex_887']
        z['residual']=z['flex']-z['ratio']
        z['form']=z['flex']-z['linear']
        for measure,data in z.items():
            for j,label in enumerate(b.TASKS):
                value=data[0,j]
                h=data[1:,j]
                se=h.std()*np.sqrt(k-1.)
                half=t.isf(.025,k-1)*se
                info=dict(**meta,task=label,term=measure)
                summary.append(dict(**info,value=value,se=se,low=value-half,high=value+half,
                                   missing=(~np.isfinite(h)).sum()))
                deletes.extend(dict(**info,region=i,value=x) for i,x in zip(ids,h,strict=True))
        print(step,'complete',flush=True)
    for name,tbl in [('grid',summary),('delete',deletes)]:
        a.write_csv(a.d.o.ROOT/'results'/('radio_act_identity_'+name+'.csv'),pd.DataFrame(tbl))
    print(pd.DataFrame(summary).query("width==6").to_string(index=False))


if __name__=='__main__':
    run()
