"""Z63. Equal-area comparison on separate sky and two co-located radio catalogs."""
import numpy as np
import pandas as pd
from . import radio_uniform_sums as a

b,g,d,rs=a.b,a.b.g,a.d,a.b.rs
MIN_HALF=200
STAGES=a.CUTS+['D_change','A_change','joint_change','exchange']
COARSE=[(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]


def split(v):
    """Zero-pad missing halves before imposing a fixed pre-veto area threshold."""
    key=v['group']
    if len(key)!=len(np.unique(key)):
        raise ValueError('duplicate group')
    k,i=np.unique(key//2,return_inverse=True)
    pairs={}
    for name,t in v.items():
        if name=='group':
            continue
        out=np.zeros((len(k),2)+t.shape[1:],dtype=t.dtype)
        out[i,key%2]=t
        pairs[name]=out
    n=pairs['cuts'][:,:,d.MAIN,0,0]
    keep=n.min(axis=1)>=MIN_HALF
    if keep.sum()<3 or np.any(pairs['cuts'][keep,...,0]<=0.):
        raise ValueError('insufficient support')
    return k,keep,pairs


def frame(k,weight,y):
    """Combine bands within one sky block at fixed pre-cut area weights."""
    if np.any(weight<=0.) or not np.isfinite(y).all():
        raise ValueError('invalid conditional mean')
    c,_,t=rs.counts(k//4,np.column_stack([weight,y.reshape(len(y),-1)*weight[:,None]]))
    return c,t[:,0],t[:,1:].reshape((len(c),)+y.shape[1:])


def convert(cuts):
    """Compensated and separate disk and annulus terms, all maps and cuts."""
    if np.any(cuts[...,0]<=0.):
        raise ValueError('empty denominator')
    v=cuts[...,1:]/cuts[...,:1]
    raw=v.reshape(v.shape[:-1]+(4,2))
    fields=np.concatenate([raw[...,:1]-raw[...,1:2],raw],axis=-1)
    return np.concatenate([fields,fields[...,1:,:,:]-fields[...,:1,:,:],
               fields[...,1:2,:,:]-fields[...,2:3,:,:]],axis=-3)


def profile(data,area,case,detail=False):
    c,w,y=data
    m,se,loo=rs.summarize(w,y)
    if m.shape!=(len(STAGES),len(d.MAPS),len(g.FIELDS)):
        raise ValueError('shape')
    out=[]
    for j,label in enumerate(STAGES):
        for k,name in enumerate(d.MAPS):
            for i,f in enumerate(g.FIELDS):
                if not detail and i>0:
                    continue
                out.append(dict(area=area,case=case,stage=label,map=name,field=f,
                     positions=w.sum(),blocks=len(c),largest=w.max()/w.sum(),
                     value=m[j,k,i],se=se[j,k,i],low=loo[:,j,k,i].min(),high=loo[:,j,k,i].max()))
    return out


def inference(data,width=6,offset=0):
    c,w,y=data
    t=y[:,4:7,0,0]
    k=g.r.region(c,width,offset)
    _,_,v=rs.counts(k,np.column_stack([w,t]))
    w,t=v[:,0],v[:,1:]
    mu,se,loo=rs.summarize(w,t)
    draws=rs.bootstrap(w,t,n=g.m.REPS)
    ci=np.percentile(draws,[.5,2.5,97.5,99.5],axis=0)
    pv=rs.sign(t/np.maximum(np.linalg.norm(t,axis=0),1.e-12),n=g.m.SIGNS)
    adj=rs.holm(pv)
    return [dict(width=width,offset=offset,stage=k,blocks=len(w),mass=w.sum(),
             largest=w.max()/w.sum(),value=mu[j],se=se[j],lo_delete=loo[:,j].min(),
             hi_delete=loo[:,j].max(),reps=g.m.REPS,lo99=ci[0,j],lo95=ci[1,j],
             hi95=ci[2,j],hi99=ci[3,j],signs=g.m.SIGNS,p=pv[j],holm=adj[j])
             for j,k in enumerate(STAGES[4:7])]


def raw(name,v):
    rows=[]
    sums=v['cuts'].sum(axis=0)
    y=convert(sums)
    for j,case in enumerate(a.CASES):
        for i,op in enumerate(STAGES):
            rows.append(dict(area=name,case=case,stage=op,
                         **dict(zip(d.MAPS,y[j,i,:,0],strict=True))))
    return rows

def overlap(k,w,v,tag):
    """Both surveys at the same position. Keep only the declared overlapping strip."""
    total=v.sum(axis=2)
    np.testing.assert_allclose(total,np.repeat(total[:,:1],3,axis=1),atol=1.e-8)
    np.testing.assert_equal(total[:,0,0],w)
    before=total[:,:1]
    groups={'SUMSS':[0,2],'NVSS':[0,1],'either':[0],'both':[0,1,2]}
    values={}
    rows=[]
    for label,keep in groups.items():
        clean=v[:,:,keep].sum(axis=2)
        values[label]=convert(np.concatenate([before,clean],axis=1))
        rows.extend(profile(frame(k,w,values[label]),'strip',label+'_'+tag))
    rows.extend(profile(frame(k,w,values['SUMSS']-values['NVSS']),'strip','paired_'+tag))
    parts=[]
    states=['neither','SUMSS','NVSS','both']
    for i,region in enumerate(a.CUTS[1:]):
        for j,state in enumerate(states):
            population=v[:,i,j]
            y=population[:,1:].reshape(len(w),4,2)
            cells,_,block=rs.counts(k//4,np.column_stack([population[:,0],y[...,0]-y[...,1]]))
            m,t=block[:,0],block[:,1:]
            if m.sum()<=m.max():
                raise ValueError('empty state')
            avg=t.sum(axis=0)/m.sum()
            loo=(t.sum(axis=0)-t)/(m.sum()-m)[:,None]
            err=np.sqrt(len(cells)-1.)*loo.std(axis=0)
            parts.append(dict(case=tag,region=region,state=state,positions=m.sum(),fraction=m.sum()/w.sum(),
                          blocks=len(cells),value=avg[0],se=err[0],T=avg[1],T_se=err[1]))
    return rows,parts


def block_rows(name,data):
    cells,mass,y=data
    return [dict(area=name,cell=key,mass=mass[i],**{k:y[i,j,0,0] for j,k in enumerate(STAGES)})
           for i,key in enumerate(cells)]


def study(name,out):
    v=a.assemble(name)
    out['raw'].extend(raw(name,v))
    key,ok,pairs=split(v)
    selected=pairs['cuts'][ok]
    k=key[ok]
    counts=pairs['cuts'][:,:,d.MAIN,0,0]
    w=counts[ok].sum(axis=1)
    rows=[]
    for j in range(len(key)):
        rows.append(dict(area=name,cell=key[j]//4,zone=key[j]%4,first=counts[j,0],
                second=counts[j,1],included=int(ok[j])))
    out['support'].extend(rows)
    all_cuts=selected.sum(axis=1)
    y=convert(all_cuts)
    for j,label in enumerate(a.CASES):
        data=frame(k,w,y[:,j])
        out['profile'].extend(profile(data,name,label,label in ['main','small','large']))
        if j==d.MAIN:
            out['block'].extend(block_rows(name,data))
            if name=='south':
                out['test']=inference(data)
                out['coarse']=[row for scale in COARSE for row in inference(data,*scale)]
                print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    first,second=[convert(selected[:,j,d.MAIN]) for j in [0,1]]
    shift=.5*(y[:,3]+y[:,4])
    for label,x in [('first',first),('second',second),('split',first-second),('shifted',shift),
                     ('net',y[:,d.MAIN]-shift),('small_main',y[:,0]-y[:,1]),
                     ('large_main',y[:,2]-y[:,1])]:
        out['profile'].extend(profile(frame(k,w,x),name,label))
    if name=='south':
        for i,label in enumerate(['deep','middle','strip']):
            sub=k%4==i
            for j in [d.MAIN,a.CASES.index('flux20')]:
                x=frame(k[sub],w[sub],y[sub,j])
                out['profile'].extend(profile(x,label,a.CASES[j]))
        sub=k%4==2
        for j,tag in enumerate(['full','flux20']):
            v=pairs['overlap'][ok][sub,:,j].sum(axis=1)
            prof,detail=overlap(k[sub],w[sub],v,tag)
            out['profile'].extend(prof)
            out['state'].extend(detail)
            # Independent reconstruction from the joint four-state counts.
            n=all_cuts[sub,d.MAIN if j==0 else a.CASES.index('flux20'),1:]
            np.testing.assert_allclose(n,v[:,:,0]+v[:,:,2],rtol=1.e-9,atol=1.e-8)
    print(name,'kept',len(k),len(key),int(w.sum()),int(counts.sum()),flush=True)


def run():
    out={k:[] for k in ['profile','support','raw','block','state']}
    for name in b.AREAS:
        study(name,out)
    for key,rows in out.items():
        b.write(key,rows)


if __name__=='__main__':
    run()
