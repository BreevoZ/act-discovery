"""W3c. Scale checks with shared calibration, regional correlation and a scale search."""
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.stats import chi2,f as f_test,t as student
from .edge_estimate import fields,estimate,SETS,TERMS,BANDS,contrast,OUT,holm
from .conditional_analysis import covariance
from .conditional_checks import merge_blocks


def shape(m,S):
    a,c,b=m
    u,v,w=S.T
    if a<=0. or b<=0.:
        raise ValueError('Nonpositive diagonal')
    mean=np.sqrt(a*b)
    relative=.5*(u/a+w/b)
    rho=c/mean
    beta=np.sqrt(a/b)
    return dict(rho=(rho,v/mean-rho*relative),beta=(beta,.5*beta*(u/a-w/b)),
                diff=(c-mean,v-mean*relative))


def vector(y,w):
    m=w@y
    return m,w[:,None]*(y-m)


def profiles(f,grid='main',index=0):
    table={}
    w=f['n']/f['n'].sum()
    for name,k in BANDS.items():
        y,var,ok,_=estimate(f,grid,contrast(*k),index)
        np.testing.assert_equal(ok,True)
        a=vector(y,w)
        table[name]=dict(moment=a,**shape(*a))
    return table


def tests(table):
    groups=[s for s in BANDS if s!='total']
    for k in ['rho','beta']:
        for u,v in combinations(groups,2):
            x,dx=table[u][k]
            y,dy=table[v][k]
            yield dict(family=k,first=u,second=v),x-y,dx-dy
    for u in groups:
        x,d=table[u]['rho']
        yield dict(family='unit',first=u,second='one'),x-1.,d


def restrictions(table):
    groups=[s for s in BANDS if s!='total']
    z,d=table['total']['beta']
    for mode in ['rank','common','same_ratio']:
        m=[]
        H=[]
        for k in groups:
            (a,c,b),S=table[k]['moment']
            u,v,w=S.T
            if mode=='rank':
                x,t=table[k]['diff']
                m.append(x)
                H.append(t)
            else:
                if k!='large':
                    m.append(a-z*z*b)
                    H.append(u-z*z*w-2*z*b*d)
                if mode=='common':
                    m.append(c-z*b)
                    H.append(v-z*w-b*d)
        yield mode,np.asarray(m),np.column_stack(H)


def omnibus(m,H):
    g,n=H.shape
    V=covariance(H)
    val=m@np.linalg.solve(V,m)
    p=chi2.sf(val,n)
    prob=f_test.sf((g-n)*val/((g-1)*n),n,g-n)
    return dict(df=n,groups=g,condition=np.linalg.cond(V),stat=val,p=p,hotelling=prob)


def compare(table,blocks):
    for key,m,d in tests(table):
        sd=np.sqrt(covariance(d))
        t=m/sd
        g=len(d)
        rec=dict(**key,groups=g,change=m,se=sd,t=t,p=2.*student.sf(abs(t),g-1),
                 largest=abs(d).max()/sd,effective=(d@d)**2/(d**4).sum())
        yield rec,pd.Series(d*np.sqrt(g/(g-1))/sd,index=blocks)


def groups(H,blocks):
    for width in [6.,12.,18.,24.,36.]:
        for off in ([0.] if width==6. else [0.,width/2.]):
            member=merge_blocks(blocks,width,off)
            h=pd.DataFrame(H).groupby(member).sum().values
            yield dict(width=width,offset=off),h


def main():
    rows=[]
    t=[]
    other=[]
    jtests=[]
    geog=[]
    for tag in SETS:
        f=fields(tag)
        block=f['block']
        for index,weight in enumerate(['main','raw']):
            tab=profiles(f,index=index)
            for s,m,h in restrictions(tab):
                jtests.append(dict(survey=tag,weight=weight,model=s,**omnibus(m,h)))
                if index==0:
                    for key,H in groups(h,block):
                        if len(H)>len(m)+2:
                            geog.append(dict(survey=tag,model=s,**key,**omnibus(m,H)))
            for rec,stat in compare(tab,block):
                if index==0:
                    rows.append(dict(survey=tag,**rec))
                    t.append(stat)
                else:
                    other.append(dict(survey=tag,**rec))
    out=pd.DataFrame(rows)
    out['holm']=holm(out.p.values)
    S=pd.concat(t,axis=1).fillna(0.).values
    rng=np.random.default_rng(94716)
    draws=65536
    maxstat=[]
    for _ in range(draws//1024):
        signs=rng.integers(0,2,size=(1024,len(S)),dtype=np.int8)*2-1
        maxstat.append(abs(signs@S).max(axis=1))
    exceed=np.concatenate(maxstat)[:,None]>=abs(out.t.values)
    out['p_max']=(1.+exceed.sum(axis=0))/(1.+draws)
    j=pd.DataFrame(jtests)
    use=j.weight=='main'
    j.loc[use,'holm']=holm(j.loc[use,'hotelling'].values)
    for name,df in dict(scale=out,scale_raw=pd.DataFrame(other),joint=j,regions=pd.DataFrame(geog)).items():
        df.to_csv(OUT/f'pairgraph_{name}.csv',index=False,float_format='%.12g')
    print(j[use].round(5).to_string(index=False))
    print(out.sort_values('p').head(5).round(5).to_string(index=False))


if __name__=='__main__':
    main()
