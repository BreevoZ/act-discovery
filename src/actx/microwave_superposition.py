"""Z52. Trial centers after canceling the expected microwave response of uniform residues."""
import numpy as np
import pandas as pd
from . import microwave_uniform_stats as g

a,s,u=g.a,g.a.s,g.u


def inference(out,code,tag,n,y,point,se,boot):
    # Both axes combined, first three maps, two displacements. Use the regional numerator.
    test=y[:,1,:,:3,0][:,g.IND]
    vals=test.reshape(len(n),-1)
    prob=s.rs.sign(vals/np.linalg.norm(vals,axis=0),n=s.SIGNS).reshape(2,3)
    for j,k in enumerate(g.IND):
        v,p=g.max_test(test[:,j])
        out['uniform_joint'].append(dict(tag=tag,trial=a.SHIFTS[k],stat=v,p=p,signs=19999))
        for ix,name in enumerate(a.m.MAPS[:3]):
            lo,hi=np.percentile(boot[:,1,k,ix],[2.5,97.5])
            out['uniform_test'].append(dict(tag=tag,trial=a.SHIFTS[k],map=name,net=n.sum(),blocks=len(n),
                      radius=2.,value=point[1,k,ix,0],se=se[1,k,ix,0],lo95=lo,hi95=hi,
                      draws=g.st.NBOOT,valid=len(boot),signs=s.SIGNS,p=prob[j,ix]))
        for i,b in enumerate(code):
            out['uniform_blocks'].append(dict(tag=tag,trial=a.SHIFTS[k],block=b,weight=n[i],
                                              **dict(zip(a.m.MAPS[:3],test[i,j],strict=True))))


def roots(out,base,point,se,loo,boot=None):
    for k,rad in enumerate(a.RADII):
        for j,name in enumerate(a.m.MAPS):
            for idx,axis in enumerate(g.LABELS[:3]):
                c,x=g.st.roots(point[k,:,j,idx])
                n,p=g.st.roots(loo[:,k,:,j,idx])
                row=dict(**base,axis=axis,radius=rad,map=name,zeros=int(c),root=float(x),
                    leave_ok=(n==1).sum(),start=point[k,10,j,idx],at_ref=point[k,g.REF,j,idx],
                    ref_se=se[k,g.REF,j,idx])
                if c==1 and (n==1).all():
                    row.update(deletion=p.std()*np.sqrt(len(loo)-1.))
                if boot is not None and idx==0:
                    d,v=g.st.roots(boot[:,k,:,j])
                    row.update(unique=(d==1).sum(),missing=(d==0).sum(),multiple=(d>1).sum())
                    if c==1 and (d==1).sum()>.95*g.st.NBOOT:
                        lo,hi=np.nanpercentile(v,[2.5,97.5])
                        row.update(lo95=lo,hi95=hi)
                out['uniform_roots'].append(row)


def application(out,tag):
    code,n,f=u.blocks(tag)
    for status in ['miss','hit','all']:
        use,count,data=g.group(n,f,status)
        for label,coef in g.MODES.items():
            design,w,y=g.contrast(count,data,coef)
            key=dict(tag=tag,status=status,model=label)
            out['uniform_design'].append(dict(**key,**design))
            if not design['valid']:
                continue
            point,se,loo=g.summary(w,y)
            boot=None
            if status=='miss' and label=='main':
                boot=g.resample(w,y[...,0])
                if len(boot)<.99*g.st.NBOOT:
                    raise ValueError('primary bootstrap invalid')
                inference(out,code[use],tag,w,y,point,se,boot)
            roots(out,key,point,se,loo,boot)
            for i,radius in enumerate(a.RADII):
                if radius!=2. and label!='main':
                    continue
                for j,trial in enumerate(a.SHIFTS):
                    for k,mapname in enumerate(a.m.MAPS):
                        entry=dict(**key,map=mapname,radius=radius,trial=trial)
                        for ax,name in enumerate(g.LABELS):
                            entry[name]=point[i,j,k,ax]
                            entry[name+'_se']=se[i,j,k,ax]
                        out['uniform_curves'].append(entry)
        for name,rec in zip(a.m.MAPS,g.requirement(count,data),strict=True):
            out['uniform_ratio'].append(dict(tag=tag,status=status,map=name,**rec))
        for factor,estimate,err in g.scan(count,data):
            for j,name in enumerate(a.m.MAPS):
                out['uniform_scan'].append(dict(tag=tag,status=status,map=name,
                                      factor=factor,value=estimate[j],se=err[j]))


def run():
    out={'uniform_'+k:[] for k in ['design','curves','roots','test','joint','blocks','ratio','scan']}
    for tag in a.q.r.rp.TAGS:
        application(out,tag)
    tests=out['uniform_test']
    if len(tests)!=12:
        raise ValueError('primary family')
    for row,p in zip(tests,s.rs.holm([x['p'] for x in tests])):
        row['holm']=p
    for k,v in out.items():
        a.h.write(k,v)
    print(pd.DataFrame(tests)[['tag','map','trial','value','se','lo95','hi95','p','holm']].to_string(index=False))
    tab=pd.DataFrame(out['uniform_roots'])
    print(tab[(tab.status=='miss')&(tab.model=='main')&(tab.axis=='both')&(tab.radius==2.)][
       ['tag','map','zeros','root','deletion','unique','lo95','hi95']].to_string(index=False))


if __name__=='__main__':
    run()
