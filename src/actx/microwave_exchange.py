"""Z52c. Test exchangeability inside A and attribute the reference sensitivity."""
import numpy as np
from astropy.io import fits
from scipy.stats import binomtest
from . import microwave_balance_stats as b

a,s,st=b.e.a,b.s,b.st
rs=s.rs
MODE=['center','sides']


def tests(tag,status,tab):
    _,n,f,minus=tab
    ns,nc=n[:,2:,0].T
    d=ns+nc
    k=d>0
    val=nc-.2*d
    point,se,_=rs.summarize(d[k],val[k])
    base=dict(tag=tag,status=status,side=int(ns.sum()),center=int(nc.sum()),signs=s.SIGNS)
    yield dict(**base,test='count',blocks=k.sum(),value=point,se=se,mean_center=point+.2,
        p=rs.sign(val[k,None],s.SIGNS)[0],
        binomial=binomtest(int(nc.sum()),int(d.sum()),p=.2).pvalue)
    odd=.5*(f[:,2:,:,1,15]-minus[:,:,:,1,15]).mean(axis=2)
    k=(ns*nc)>0
    w=(ns*nc)[k]/d[k]
    first=odd[k,1]*(ns[k]/d[k])[:,None]
    second=odd[k,0]*(nc[k]/d[k])[:,None]
    x=first-second
    p=rs.sign(x,s.SIGNS)
    z,se,_=rs.summarize(w,x)
    for j,name in enumerate(a.m.MAPS):
        yield dict(**base,test=name,blocks=k.sum(),value=z[j],se=se[j],p=p[j],
              mean_center=first[:,j].sum()/w.sum(),mean_sides=second[:,j].sum()/w.sum())


def reallocate(n,f,minus):
    """Expected alternative sufficient sums for fixed subclass counts per block."""
    r=n[:,2:]
    q=r/np.maximum(r.sum(axis=1,keepdims=True),1.)
    def spread(v):
        return b.expand(q,v)*v.sum(axis=1,keepdims=True)
    x=f.copy()
    x[:,2:]=spread(f[:,2:])
    return x,spread(minus)


def curves(n,f,minus,case):
    w,y=b.local(n,f,minus,b.ALPHA[case])
    pt,_,loo=st.estimates(w,y)
    data=np.concatenate([pt[None],loo])[:,2]
    return np.moveaxis(data,-1,-2)


def summary(main,expected,actual):
    rows=[]
    roots=[st.roots(z)[1] for z in (main,expected,actual)]
    for j,name in enumerate(a.m.MAPS):
        for what,series in [('gradient',[z[...,15] for z in (main,expected,actual)]),('root',roots)]:
            u,v,w=[z[:,j] for z in series]
            row=dict(test=what,map=name,main=u[0],redistributed=v[0],observed=w[0])
            for k,x in [('count',v-u),('mark',w-v),('total',w-u)]:
                row[k]=x[0]
                if np.all(np.isfinite(x)):
                    row[k+'_se']=x[1:].std()*np.sqrt(len(x)-2.)
            rows.append(row)
    return rows


def temperature(tag,code):
    """Measure both potential T components at 7.5 arcsec, unaggregated."""
    t,flag=a.sample(tag)
    use=(~flag)&((t.x.values%3==1)|(t.y.values%3==1))
    t=t[use]
    x,y=t.x.values.astype(int),t.y.values.astype(int)
    center=(x%3==1)&(y%3==1)
    group=rs.sky_blocks(t.ra.values,t.dec.values)
    index=np.searchsorted(code,group)
    np.testing.assert_equal(code[index],group)
    value=np.zeros((len(x),2,2))
    order=np.argsort(y,kind='stable')
    with fits.open(a.m.x.raw('tsznull'),memmap=True) as hd:
        a.m.grid(hd[0].header,'tsznull')
        for i in range(0,len(y),512):
            k=order[i:i+512]
            pt=a.box(x[k],y[k])
            image=hd[0].data[pt['v'],pt['u']].astype(float)
            for ax in [1.,-1.]:
                for ay in [1.,-1.]:
                    h=a.measure(pt,np.full(len(k),ax),np.full(len(k),ay),[image],
                        radii=np.array([2.]),shifts=np.array([7.5]))[:,0,0,0]
                    value[k,int(ax<0),0]+=.5*h[:,1]
                    value[k,int(ay<0),1]+=.5*h[:,2]
    return index,center,value


def audit(tab,index,center,value):
    _,n,f,minus=tab
    for j,subset in enumerate([~center,center]):
        np.testing.assert_equal(np.bincount(index[subset],minlength=len(n)),n[:,2+j,0])
        v=np.zeros((len(n),2,2))
        np.add.at(v,index[subset],value[subset])
        np.testing.assert_allclose(v[:,0],f[:,2+j,:,1,15,1],rtol=0.,atol=1.e-10)
        np.testing.assert_allclose(v[:,1],minus[:,j,:,1,15,1],rtol=0.,atol=1.e-10)


def projections(n,index,value):
    """Linear coefficients of the alternative estimate when a label is reassigned."""
    scores=[]
    for case in MODE:
        p=b.ALPHA[case]
        mult=max(p)
        d,_=b.local(n,n,n[:,2:],p)
        w=n[:,:2]-b.summed(n[:,2:],p)[:,None]
        scale=mult*.5/(n.sum(axis=1)*d.sum(axis=0))
        factors=scale[:,None]*(w[:,::-1]+mult)
        part=factors[index]*value
        scores.append((part[:,1]-part[:,0]).sum(axis=1))
    return np.column_stack(scores)


def permute(index,center,score,draws=19999):
    """Randomly choose the observed central count from A within each sky cell."""
    rng=np.random.default_rng(941871)
    ref=np.zeros((draws,2))
    observed=np.zeros(2)
    variance=np.zeros(2)
    for j in np.unique(index):
        z=score[index==j]*np.array([1.,-1.])
        c=center[index==j]
        m=c.sum()
        if m==0 or m==len(z):
            continue
        z-=z.mean(axis=0)
        variance+=m*(len(z)-m)/(len(z)*(len(z)-1.))*(z*z).sum(axis=0)
        observed+=z[c].sum(axis=0)
        # Permutations of the same row template are independent between rows.
        loc=np.broadcast_to(np.arange(len(z)),(draws,len(z)))
        ref+=z[rng.permuted(loc,axis=1)[:,:m]].sum(axis=1)
    p=(1+(abs(ref)>=abs(observed)-1.e-10).sum(axis=0))/(draws+1.)
    return [dict(reference=key,change=observed[k],sd=np.sqrt(variance[k]),draws=draws,
            mean=ref[:,k].mean(),empirical_sd=ref[:,k].std(),p=p[k]) for k,key in enumerate(MODE)]


def analyze(tag,tab):
    code,n,full,opp=tab
    f,minus=full[:,:,:,1],opp[:,:,:,1]
    main=curves(n,f,minus,'main')
    ref=reallocate(n,f,minus)
    changes=[]
    for case in MODE:
        alt=curves(n,f,minus,case)
        new=curves(n,*ref,case)
        changes.extend(dict(tag=tag,reference=case,**row) for row in summary(main,new,alt))
    index,center,value=temperature(tag,code)
    audit(tab,index,center,value)
    out=permute(index,center,projections(n,index,value))
    for row in out:
        row.update(tag=tag)
        key=row['reference']
        estimate,=[t['mark'] for t in changes if t['map']=='tsznull' and
                   t['test']=='gradient' and t['reference']==key]
        np.testing.assert_allclose(row['change'],estimate,rtol=0.,atol=1.e-10)
    return changes,out


def run():
    a.m.pr.check_inputs(['tsznull'])
    test=[]
    changes=[]
    perm=[]
    for tag in a.q.r.rp.TAGS:
        data=b.e.counts(tag)
        for g in ['miss','hit']:
            tab=b.reduce(data,g,6)
            test.extend(tests(tag,g,tab))
            if g=='miss':
                v,z=analyze(tag,tab)
                changes.extend(v)
                perm.extend(z)
    assert len(test)==20 and len(perm)==4
    for x in [test,perm]:
        for r,p in zip(x,rs.holm([z['p'] for z in x])):
            r['holm']=p
    for name,rows in [('test',test),('decomposition',changes),('permutation',perm)]:
        a.h.write('exchange_'+name,rows)
    print('validated individual T responses and conditional mark changes',flush=True)


if __name__=='__main__':
    run()
