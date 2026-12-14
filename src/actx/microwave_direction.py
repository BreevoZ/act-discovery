"""Z53. Do the two signed slope curves change when the count dominance flips?"""
import numpy as np
import pandas as pd
from . import microwave_orientation as g

a,b,s,st=g.a,g.b,g.s,g.st
MAPS=a.m.MAPS
T=MAPS.index('tsznull')
FEATURES=['favored','other','difference','sum']


def details(base,v,se,fields):
    for k,label in enumerate(st.AXES):
        for m,name in enumerate(fields):
            yield dict(**base,axis=label,map=name,value=v[k,m],se=se[k,m])


def primary(out,tag,table,group):
    code,w,y=g.matched(table,group)
    val,err,_,score=g.at_zero(code,w,y[:,:,:,10])
    row=score[:,T]
    p=g.rs.sign(row[:,None]/np.linalg.norm(row),s.SIGNS)[0]
    # Refit denominators on shared draws for reported percentile intervals.
    z=y[:,:,0,10,T]-y[:,:,1,10,T]
    draw=st.bootstrap(w,z,seed=593721)[:,2]
    lo,hi=np.percentile(draw,[2.5,97.5])
    base=dict(tag=tag,group=group)
    out['test'].append(dict(**base,blocks=len(w),west=(w[:,0]>0).sum(),north=(w[:,1]>0).sum(),
           value=val[2,T],se=err[2,T],p=p,lo95=lo,hi95=hi,signs=s.SIGNS,draws=len(draw)))
    for k,block in enumerate(code):
        out['blocks'].append(dict(**base,block=block,w0=w[k,0],w1=w[k,1],
                                    y0=z[k,0],y1=z[k,1]))
    pt,se,loo,n,x=g.curve_stats(w,y)
    if group!='interaction':
        old=pd.read_csv(a.h.OUT/'microwave_shift_curves.csv')
        old=old[(old.tag==tag)&(old.area=='B_'+group)&(old['map']=='tsznull')&
                (old.axis=='both')&(old.radius==2.)].sort_values('trial')
        np.testing.assert_allclose(pt[2,:,T,3],old.parallel.values,atol=1.e-9)
    for j,axis in enumerate(st.AXES):
        for k,label in enumerate(FEATURES):
            for m,name in enumerate(MAPS):
                if j!=2 and m!=T:
                    continue
                root=x[:,j,m,k]
                key=dict(**base,axis=axis,map=name,feature=label)
                item=dict(**key,origin=pt[j,10,m,k],origin_se=se[j,10,m,k],
                      at_7p5=pt[j,15,m,k],at_7p5_se=se[j,15,m,k],zeros=n[0,j,m,k],
                      root=root[0],regions=len(w),valid=np.isfinite(root[1:]).sum())
                if np.isfinite(root).all():
                    item.update(root_se=root[1:].std()*np.sqrt(len(w)-1.))
                out['roots'].append(item)
                if m==T:
                    for i,d in enumerate(a.SHIFTS):
                        out['curves'].append(dict(**key,trial=d,value=pt[j,i,m,k],se=se[j,i,m,k]))
    if group=='interaction':
        return
    # Apply the fitted sum zero to the individual-curve difference, refit per deletion.
    ref=x[:,2,T,3]
    delta=x[:,2,T,0]-x[:,2,T,1]
    y=np.concatenate([pt[None],loo])[:,2,:,T,2]
    residual=st.interpolate(y,ref)
    for v,label in [(delta,'root_change'),(residual,'at_common')]:
        line=dict(**base,test=label,reference=ref[0],value=v[0],valid=np.isfinite(v[1:]).sum())
        if np.isfinite(v).all():
            line['se']=v[1:].std()*np.sqrt(len(w)-1.)
        out['transfer'].append(line)


def comparisons(out,tag,table,perp,off,group):
    for name,tab,ref,trim,width in [('origin',table,False,False,6),('clear',table,False,True,6),
        ('cluster12',table,False,False,12),('cluster18',table,False,False,18),
        ('cluster30',table,False,False,30),('rotated',perp,False,False,6),
        ('A',table,True,False,6),('dipole',off,False,False,6)]:
        code,w,y=g.matched(tab,group,ref,trim,width)
        fields=['on','displaced','on_minus_off'] if name=='dipole' else MAPS
        v=y if name=='dipole' else y[:,:,:,10]
        if ref and group=='interaction':
            # Each state uses its own A mean. Some cells do not contain all six classes.
            assert len(code)>5
        a1,se,*_=g.at_zero(code,w,v)
        base=dict(tag=tag,group=group,case=name,blocks=len(code))
        out['checks'].extend(details(base,a1,se,fields))
    code,w,v=g.matched(table,group)
    ra,dec,o,_=g.geometry(code)
    gsum=v[:,:,0,10,T]-v[:,:,1,10,T]
    for j,label in enumerate(st.AXES[:2]):
        for k,m in [('same',j),('across',1-j)]:
            for sign in [-1,1]:
                sel=(o[:,m]==sign)&(w[:,j]>0)
                if sel.sum()<4:
                    continue
                h=w[sel,j]
                f=gsum[sel,j]
                point,err,_=g.rs.summarize(h,f)
                out['sectors'].append(dict(tag=tag,group=group,axis=label,by=k,orientation=sign,
                                       regions=sel.sum(),value=point,se=err))


def run():
    out={k:[] for k in ['test','blocks','curves','roots','transfer','checks','sectors','attribution']}
    for tag in a.q.r.rp.TAGS:
        t=g.gradients(tag)
        u=g.gradients(tag,True)
        v=g.displaced(tag)
        for status in g.GROUP:
            primary(out,tag,t,status)
            comparisons(out,tag,t,u,v,status)
        out['attribution'].extend(g.roots_decomposition(tag,t))
    test=out['test']
    if len(test)!=6:
        raise ArithmeticError('six tests')
    for row,p in zip(test,g.rs.holm([r['p'] for r in test])):
        row.update(holm=p)
    for label,v in out.items():
        a.h.write('orientation_'+label,v)
    for k in ['test','transfer']:
        print(pd.DataFrame(out[k]).to_string(index=False))


if __name__=='__main__':
    run()
