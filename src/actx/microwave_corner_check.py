"""Z54b. Tests at the common corner with both radio centers and native sky labels."""
import numpy as np
import pandas as pd
from . import microwave_corner_pixel as p

c,a,rs=p.c,p.a,p.rs
o=c.o
rp=a.q.r.rp
AXES=['west','north','mean','difference']
T=c.T


def indices(t,q):
    # The subtraction and inpainting masks have separate component namespaces.
    loc=pd.Index(t.component).get_indexer(q.component)
    loc[(q['mask']!='S')|(q.group!='single')]=-1
    valid=loc>=0
    np.testing.assert_array_equal(np.sort(loc[valid]),np.arange(len(t)))
    np.testing.assert_array_equal(t.iloc[loc[valid]][['x','y']].values,q.loc[valid,['x','y']].values)
    return loc


def survey(tag):
    t,flag,d=p.collect(tag)
    positions=d['position']
    q=rp.targets(tag)
    pairs=rp.data(q,tag)
    loc=indices(t,q)
    k=(loc[pairs['center']]>=0)&(pairs['slot']==0)
    match=loc[pairs['center'][k]]
    if not np.isin(np.arange(len(t)),loc).all():
        raise ArithmeticError('unmapped field')
    def binary(x,y):
        radius=60.*abs(rp.p.geo.vector(t.ra.values,t.dec.values,x,y))
        worst=radius.max()+40.
        if worst>=rp.p.LIMIT-1.e-6:
            raise ValueError('saved matches incomplete')
        sep=60.*abs(rp.p.geo.vector(x[match],y[match],pairs['ra'][k],pairs['dec'][k]))
        return np.bincount(match[sep<=40.],minlength=len(t))>0,worst
    half,_=binary((t.ra.values-.5/120.)%360.,t.dec.values+.5/120.)
    np.testing.assert_equal(half,flag)
    at,worst=binary(*positions.T)
    cells=rs.sky_blocks(t.ra.values,t.dec.values)
    code,j=np.unique(cells,return_inverse=True)
    _,_,mid,clear=o.geometry(code)
    exact=np.column_stack(o.lc.orient(*positions.T))
    n=np.bincount(2*flag.astype(int)+at,minlength=4)
    record=dict(tag=tag,fields=len(flag),miss_miss=n[0],miss_hit=n[1],hit_miss=n[2],
           hit_hit=n[3],required_arcsec=worst,saved_arcsec=rp.p.LIMIT,
           orientation_changes=(exact!=mid[j]).sum())
    return record,dict(cells=cells,mid=mid[j],clear=clear[j],exact=exact,raw=d['corner'],
                       half=flag,corner=at)


def features(z):
    x,y=z[...,0],z[...,1]
    return np.stack([x,y,.5*(x+y),x-y],axis=-1)


def stats(block,z,signs=False):
    code,n,tot=rs.counts(block,z)
    val,se,_=rs.summarize(n,tot)
    prob=None
    if signs:
        x=tot.reshape(len(n),-1)
        prob=rs.sign(x/np.linalg.norm(x,axis=0),n=a.s.SIGNS).reshape(val.shape)
    return len(code),val,se,prob


def distribution(z):
    return np.stack([np.sign(z),np.sign(z)*(abs(z)>30.),np.clip(z,-30.,30.)],axis=1)


def evaluate(out,tag,d):
    for label,flag in [('half',d['half']),('corner',d['corner'])]:
        for status,use in [('miss',~flag),('hit',flag),('all',np.ones_like(flag))]:
            if label=='corner' and status=='all':
                continue
            block=d['cells'][use]
            g=d['raw'][use]
            mid=d['mid'][use]
            base=dict(tag=tag,assignment=label,status=status,fields=use.sum())
            cases=dict(mid=mid,corner=d['exact'][use],raw=np.ones_like(mid))
            for key,orient in cases.items():
                raw=g*orient[:,None]
                v=features(raw)
                primary=label=='half' and tag!='pooled' and key=='mid'
                n,mean,se,_=stats(block,v)
                if primary:
                    prob=stats(block,v[:,T],True)[-1]
                for j,name in enumerate(a.m.MAPS):
                    for i,axis in enumerate(AXES):
                        row=dict(**base,measure=key,blocks=n,axis=axis,map=name,value=mean[j,i],se=se[j,i])
                        out['checks'].append(row)
                        if primary and j==T and i!=2:
                            out['axes'].append(dict(**row,p=prob[i],signs=a.s.SIGNS))
                if key!='mid' or label!='half':
                    continue
                primary=tag!='pooled' and status=='miss'
                n,w,e,sign=stats(block,distribution(raw[:,T]),primary)
                for j,h in enumerate(['sign','tail','clipped']):
                    for i,axis in enumerate(AXES[:2]):
                        row=dict(**base,test=h,axis=axis,blocks=n,value=w[j,i],se=e[j,i])
                        if primary:
                            row.update(p=sign[j,i],signs=a.s.SIGNS)
                        out['shape'].append(row)


def extend(out,tag,data):
    group,count,z=data['group'],data['count'],data['total']
    _,_,o1,_=o.geometry(group[:,0])
    vectors=features(z*o1[:,None,None,:])
    old=pd.read_csv(a.h.OUT/'microwave_corner_curves.csv')
    for status in c.STATUS:
        use={'miss':group[:,1]==0,'hit':group[:,1]==1,'all':np.ones(len(group),bool)}[status]
        code,j=np.unique(group[use,0],return_inverse=True)
        y=np.zeros((len(code),len(p.GRID),4,4))
        np.add.at(y,j,vectors[use])
        n=np.bincount(j,weights=count[use])
        point,se,loo=rs.summarize(n,y)
        draws=None
        if status!='hit':
            draws=rs.bootstrap(n,y[:,:,T].reshape(len(n),-1),a.s.REPS).reshape(-1,len(p.GRID),4)
        for k,name in enumerate(a.m.MAPS):
            for i,axis in enumerate(AXES):
                base=dict(tag=tag,status=status,map=name,axis=axis)
                v=point[:,k,i]
                if i<3:
                    earlier=old[(old.tag==tag)&(old.status==status)&(old['map']==name)&
                           (old.axis==c.AXES[i])].sort_values('trial')
                    np.testing.assert_allclose(earlier.value,v[p.ANCHOR:],atol=2.e-9,rtol=0.)
                for x,w,e in zip(p.GRID,v,se[:,k,i]):
                    out['extended'].append(dict(**base,trial=x,value=w,se=e))
                hits,root=c.st.roots(v,p.GRID)
                valid,r=c.st.roots(loo[:,:,k,i],p.GRID)
                line=dict(**base,regions=len(code),zeros=int(hits),root=float(root),
                          leave_unique=(valid==1).sum())
                if hits==1 and np.isfinite(r).all():
                    line.update(root_se=r.std()*np.sqrt(len(code)-1.))
                if draws is not None and k==T:
                    m,b=c.st.roots(draws[:,:,i],p.GRID)
                    line.update(unique=(m==1).sum(),absent=(m==0).sum(),multiple=(m>1).sum())
                    if hits==1 and (m==1).mean()>=.95:
                        lo,hi=np.nanpercentile(b,[2.5,97.5])
                        line.update(lo95=lo,hi95=hi)
                out['roots'].append(line)


def run():
    out={k:[] for k in ['checks','axes','shape','extended','roots','assignment']}
    data=[]
    for tag in rp.TAGS:
        rec,d=survey(tag)
        data.append(d)
        out['assignment'].append(rec)
        evaluate(out,tag,d)
        extend(out,tag,p.collect(tag)[2])
    pooled={k:np.concatenate([tab[k] for tab in data]) for k in data[0]}
    evaluate(out,'pooled',pooled)
    for key,h in [('axes',18),('shape',12)]:
        r=[x for x in out[key] if 'p' in x]
        if len(r)!=h:
            raise ArithmeticError(key)
        for row,v in zip(r,rs.holm([q['p'] for q in r])):
            row['holm']=v
    for key,rows in out.items():
        a.h.write('corner_'+key,rows)
    for key in ['assignment','axes']:
        print(pd.DataFrame(out[key]).round(5).to_string(index=False))


if __name__=='__main__':
    run()
