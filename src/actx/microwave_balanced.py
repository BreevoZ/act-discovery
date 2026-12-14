"""Z52b. Control for geographic sign imbalance before fitting microwave offsets."""
import numpy as np
import pandas as pd
from . import microwave_balance_stats as b

a,s,st=b.e.a,b.s,b.st


def case(out,tag,group,tab,width,kind,ref='main',scale='all',diagonal=False):
    code,n,z,v=tab
    w,y=b.local(n,z,v,b.ALPHA[ref],scale,diagonal)
    design=b.diagnosed(w)
    base=dict(tag=tag,status=group,case=kind,width=width)
    out['balance_design'].append(dict(**base,**design))
    primary=width==6 and kind=='main' and group=='miss'
    if not design['valid']:
        if primary:
            raise ArithmeticError('unstable contrast')
        return
    point,se,loo=b.standardize(w,y)
    bootstrap=None
    if primary:
        bootstrap=b.draws(w,y[:,:,1,:,:3])
        if len(bootstrap)<.98*st.NBOOT:
            raise ArithmeticError('unstable bootstrap')
        prob,ci=b.infer(w,y[:,:,1,15,:3],bootstrap[:,15,:])
        for j,key in enumerate(a.m.MAPS[:3]):
            out['balance_test'].append(dict(**base,map=key,value=point[2,1,15,j],se=se[2,1,15,j],
                     lo95=ci[0,j],hi95=ci[1,j],p=prob[j],draws=st.NBOOT,
                     valid=len(bootstrap),signs=s.SIGNS))
        for j,cell in enumerate(code):
            row=dict(tag=tag,block=cell,w0=w[j,0],w1=w[j,1])
            for k,name in enumerate(a.m.MAPS):
                row.update({name+'_0':y[j,0,1,15,k],name+'_1':y[j,1,1,15,k]})
            out['balance_blocks'].append(row)
    for j,name in enumerate(a.m.MAPS):
        for k,radius in enumerate(a.RADII):
            if not primary and k!=1:
                continue
            for ax,axis in enumerate(st.AXES):
                if not primary and ax!=2:
                    continue
                key=dict(**base,radius=radius,map=name,axis=axis)
                curve=point[ax,k,:,j]
                err=se[ax,k,:,j]
                count,x=st.roots(curve)
                valid,a1=st.roots(loo[:,ax,k,:,j])
                item=dict(**key,zeros=int(count),root=float(x),leave_ok=(valid==1).sum(),regions=len(code),
                          value=curve[15],se=err[15],origin=curve[10],origin_se=err[10])
                if count==1 and (valid==1).all():
                    item.update(root_se=a1.std()*np.sqrt(len(code)-1.))
                if primary and j<3 and k==1 and ax==2:
                    hits,root=st.roots(bootstrap[:,:,j])
                    item.update(unique=(hits==1).sum(),multiple=(hits>1).sum(),absent=(hits==0).sum())
                    if (hits==1).sum()>.95*st.NBOOT:
                        lo,hi=np.nanpercentile(root,[2.5,97.5])
                        item.update(lo95=lo,hi95=hi)
                out['balance_roots'].append(item)
                if primary or (group=='miss' and width==6):
                    for i,trial in enumerate(a.SHIFTS):
                        out['balance_curves'].append(dict(**key,trial=trial,value=curve[i],se=err[i]))
    return point,loo


def unbalanced(tab):
    _,n,f,minus=tab
    count=n[:,0]+n[:,1]-.8*n[:,2:].sum(axis=1)
    odd=f[:,0]-f[:,1]-.4*(f[:,2:]-minus).sum(axis=1)
    # Twice the signed average in Z52a to match the local difference scale.
    y=2.*odd
    return b.standardize(count,y)[::2]


def paired(out,tag,curves):
    for case,(p,d) in curves.items():
        if case=='main':
            continue
        for j,key in enumerate(a.m.MAPS):
            def measurement(series):
                values=np.concatenate([series[0][None],series[1]])
                return values[:,2,1,:,j]
            ref=measurement(curves['main'])
            alt=measurement((p,d))
            left=st.roots(ref)[1]
            right=st.roots(alt)[1]
            diff=left-right
            v=ref[:,15]-alt[:,15]
            item=dict(tag=tag,reference=case,map=key,value=v[0],se=v[1:].std()*np.sqrt(len(d)-1.),
                 root=left[0],other=right[0],change=diff[0])
            if np.isfinite(diff).all():
                item.update(change_se=diff[1:].std()*np.sqrt(len(d)-1.))
            out['balance_change'].append(item)


def run():
    out={'balance_'+k:[] for k in ['design','test','blocks','roots','curves','change']}
    for tag in a.q.r.rp.TAGS:
        data=b.e.counts(tag)
        for width in [6,12,18,30]:
            for label in ['miss','hit','all']:
                if width!=6 and label!='miss':
                    continue
                tab=b.reduce(data,label,width)
                def one(k,**kw):
                    return case(out,tag,label,tab,width,k,**kw)
                results={'main':one('main')}
                if width==6 and label=='miss':
                    for mode in ['center','sides','plain']:
                        results[mode]=one(mode,ref=mode)
                    results.update(ordinary=one('ordinary',ref='plain',scale='B'),
                      bfields=one('bfields',scale='B'),fixed=one('fixed',scale='flat'),
                      diagonal=one('diagonal',diagonal=True),unbalanced=unbalanced(tab))
                    paired(out,tag,{k:v for k,v in results.items() if v is not None})
    rows=out['balance_test']
    if len(rows)!=6:
        raise ValueError('family')
    for row,h in zip(rows,s.rs.holm([x['p'] for x in rows])):
        row['holm']=h
    tab=pd.DataFrame(out['balance_roots'])
    old=pd.read_csv(a.h.OUT/'microwave_shift_roots.csv')
    for tag in a.q.r.rp.TAGS:
        for name in a.m.MAPS:
            p=tab[(tab['map']==name)&(tab.tag==tag)&(tab.case=='ordinary')].iloc[0]
            r=old[(old['map']==name)&(old.tag==tag)&(old.area=='B_miss')&
                  (old.radius==2.)&(old.axis=='both')].iloc[0]
            np.testing.assert_allclose(p.root,r.root,atol=1.e-9,rtol=0.,equal_nan=True)
    for k,v in out.items():
        if v:
            a.h.write(k,v)
    print(pd.DataFrame(rows).to_string(index=False))
    print(tab[(tab.status=='miss')&(tab['map']=='tsznull')&(tab.radius==2.)&(tab.axis=='both')][
           ['tag','case','width','value','se','root','root_se']].to_string(index=False))


if __name__=='__main__':
    run()
