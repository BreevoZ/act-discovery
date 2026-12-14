"""Z66. Compare the center and reference ring and test nominal beam scaling."""
import numpy as np
import pandas as pd
from . import radio_shell_data as s

a,rs,d=s.a,s.rs,s.d
PARTS=['disk_far','ring_far','core_middle']
TERMS=PARTS+['small','main','core_far','middle_far','side_far','disk_core']


def pieces(t):
    """Linear contrasts on final shell means, preserving each component's pixel areas."""
    inner,side,middle,disk,ring,outer=np.moveaxis(t[...,11:],-1,0)
    return np.stack([disk-outer,ring-outer,inner-middle,inner-side,disk-ring,
                     inner-outer,middle-outer,side-outer,disk-inner],axis=-1)


def aggregate(data,use):
    def get(k):
        x=data[k][use]
        return rs.counts(data['cell'][use],x)[2]
    count=get('n')
    v=get('values')
    paired=v[:,0]-v[:,1]
    return (np.unique(data['cell'][use]),count,np.concatenate([v,paired[:,None]],axis=1),
            get('beam'),get('residual'))


def eligible(data):
    band=data['band']
    for label,mask in [('all',band>=0),('bright',band>=4),('under20',band<3)]+[
            (name,band==j) for j,name in enumerate(a.BANDS)]:
        if np.unique(data['cell'][mask]).size<4:
            continue
        yield label,'main',mask
        if label in ['bright','low','under20']:
            k=mask&(data['stable']==1)
            if k.any():
                yield label,'stable',k


def summary(mass,x):
    mu,se,loo=rs.summarize(mass,x)
    return mu,se,loo[:,2].min(axis=0),loo[:,2].max(axis=0)


def point(meta,name,lab,lo,hi,t,i,j):
    mu,se,low,high=t
    on,ref,val=mu[:,i,j]
    a,b,c=se[:,i,j]
    return dict(**meta,map=name,term=lab,lo=lo,hi=hi,on=on,on_se=a,ref=ref,
                ref_se=b,value=val,se=c,lo_delete=low[i,j],hi_delete=high[i,j])


def analyze(name,data,out,tests):
    for label,condition,use in eligible(data):
        k,m,v,beam,res=aggregate(data,use)
        meta=dict(area=name,band=label,cut=condition,n=int(m.sum()),cells=len(k),largest=m.max()/m.sum())
        prof=summary(m,v)
        far=summary(m,v-v[...,[-1]])
        delta=pieces(v)
        check=summary(m,delta)
        mu,err,loo=rs.summarize(m,res)
        beta=beam.sum(axis=0)/m.sum()
        main=label in ['bright','low'] and condition=='main'
        tag=a.hname(name,label)
        for j,key in enumerate(d.MAPS):
            for z,(lab,(lo,hi)) in enumerate(zip(s.LABELS,s.RANGES,strict=True)):
                for part,record in [('profile',prof),('far',far)]:
                    out[part].append(point(meta,key,lab,lo,hi,record,j,z))
            for z,lab in enumerate(TERMS):
                out['contrast'].append(point(meta,key,lab,np.nan,np.nan,check,j,z))
                if main and key=='tsznull' and lab in PARTS:
                    tests['shell'][tag+'_'+lab]=k,m,delta[:,2,j,z]
            for z,width in enumerate(s.WIDTHS):
                out['beam'].append(dict(**meta,map=key,width=width,ratio=beta[z],
                    actual=check[0][2,j,3],predicted=check[0][2,j,3]-mu[j,z],
                    value=mu[j,z],se=err[j,z],lo_delete=loo[:,j,z].min(),hi_delete=loo[:,j,z].max()))
                if main and key!='triple' and width==1.6:
                    tests['beam'][tag+'_'+key]=k,m,res[:,j,z]


def validate(rows):
    # Z65 'radius6' has the same support including displaced controls.
    prev=pd.read_csv(s.o.ROOT/'results/radio_direct_check.csv')
    x=pd.DataFrame(rows)
    ref=prev[prev.case=='radius6']
    x=x[(x.term=='main')&(x.cut=='main')]
    t=ref.merge(x,on=['area','band','map'],validate='one_to_one')
    if len(t)!=len(ref):
        raise ArithmeticError('missing Z65 controls')
    np.testing.assert_equal(t.n_x.values,t.n_y.values)
    for col in ['on','ref','value','se']:
        np.testing.assert_allclose(t[col+'_x'],t[col+'_y'],atol=1.e-6,rtol=0.)
    print('6 arcmin clearance checks',len(t),flush=True)


def infer(out,tests):
    for name,samples in tests.items():
        if len(samples)!=9:
            raise ValueError('family')
        pairs=[(k,None) for k in samples]
        for tag,(k,n,v) in samples.items():
            out['block'].extend(dict(family=name,sample=tag,cell=i,n=p,total=x)
                         for i,p,x in zip(k,n,v,strict=True))
        for scale in [(6,0)]+a.c.COARSE:
            dest='test' if scale[0]==6 else 'coarse'
            out[dest].extend(dict(family=name,**r) for r in a.c.inference(samples,scale,pairs))


def run():
    out={k:[] for k in ['profile','far','contrast','beam','test','coarse','block']}
    tests={'shell':{},'beam':{}}
    for name in s.b.b.AREAS:
        analyze(name,s.collect(name),out,tests)
    validate(out['contrast'])
    infer(out,tests)
    for name,rows in out.items():
        s.write(name,rows)
    print(pd.DataFrame(out['test'])[['family','sample','value','se','lo95','hi95','holm']].to_string(index=False))


if __name__=='__main__':
    run()
