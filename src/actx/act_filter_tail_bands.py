"""Z124. Extremal broad flat spectra by linear-time prefix search and infinite tail."""
import numpy as np
from . import act_filter_tail_transform as g

a,t,f,k=g.a,g.t,g.f,g.k


def prefix(y):
    weight=2.*np.arange(len(y))+1.
    return np.vstack([np.zeros(2),np.cumsum(weight[:,None]*y,axis=0)])


def maximum(y,first=32):
    """Sharp finite maximum for b>=2a. Edges in [a,b), C_l constant."""
    if first<0 or 2*first>len(y) or not np.isfinite(y).all() or np.any(y<=0.):
        raise ValueError('bands')
    x=prefix(y)
    b=np.arange(max(1,2*first),len(y)+1)
    z=1.
    for step in range(60):
        p=x[:,1]-z*k.BASE*x[:,0]
        record=p[first:]<=np.minimum.accumulate(p[first:])
        index=np.maximum.accumulate(np.where(record,np.arange(first,len(p)),first))
        a=index[b//2-first]
        j=np.argmax(p[b]-p[a])
        i,l=a[j],b[j]
        A,V=x[l]-x[i]
        val=V/(k.BASE*A)
        if abs(z-val)<1.e-13:
            return dict(start=i,end=l-1,ratio=val,steps=step+1,possible=len(b),
                   bands=(b//2-first+1).sum())
        z=val
    raise ArithmeticError('fractional search')


def brute(y,low):
    j=np.arange(len(y))
    best=0.
    pos=None
    for i in range(low,len(y)//2+1):
        p=q=0.
        for h in j[i:]:
            p+=(2*h+1)*y[h,0]
            q+=(2*h+1)*y[h,1]
            if h+1>=2*i and q>best*k.BASE*p:
                best=q/(k.BASE*p)
                pos=(i,h)
    return best,pos


def tail_upper(row,count):
    """Uniform over b >= count, with 0.1 percent slack on T and D."""
    u=t.KAPPA*(1.+1./np.sqrt(2.))/.75/count**1.5
    delta=.999*row.margin-u*1.001*row['T']
    ref=1.001*k.BASE*(row.A+u*row.TA)
    if delta<=0.:
        raise ValueError('increase transform length')
    return 1.-delta/ref


def powers(area,symbol):
    table=f.pd.read_csv(a.ROOT/'results'/'act_filter_tail_degrees.csv')
    z=table[table.area==area]
    np.testing.assert_array_equal(z.ell,np.arange(g.COUNT))
    return z[[symbol+'A',symbol+'V']].values


def run():
    budget=f.pd.read_csv(a.ROOT/'results'/'act_filter_tail_budget.csv')
    summaries=[]
    tests=[]
    for _,row in budget.iterrows():
        key=dict(area=row.area,layer=row.layer)
        y=powers(row.area,'y' if row.layer==a.MAPS[0] else 'T')
        cap=tail_upper(row,len(y))
        # Reference implementation uses direct looped sums over shorter bands.
        for first in [0,1,8,16,32,64,128,256,512,1024,2048]:
            z=maximum(y,first)
            err=np.nan
            if first<=64:
                ref=brute(y[:600],first)[0]
                err=abs(ref-maximum(y[:600],first)['ratio'])
                if err>1.e-10:
                    raise ArithmeticError('prefix search')
            tests.append(dict(**key,first=first,**z,direct=err))
            if first==t.LOW:
                v=k.ratio(y[first:])
                single=k.widest(y[first:],first)
                # Only for the finite part, use deliberately adverse perturbations.
                r=y.copy()
                r[:,0]-=1.e-7*row.A
                r[:,1]+=1.e-7*row.V
                stress=maximum(r,first)['ratio']
                worst=max(stress,cap,row.V/(k.BASE*row.A))
                summaries.append(dict(**key,**z,finite_stress=stress,tail=cap,conservative=worst,
                    white=row.V/(k.BASE*row.A),narrow=v.max(),degree=v.argmax()+first,
                    failures=(v>=1.).sum(),width=single[0],lo=single[1],hi=single[2],
                    high=k.ratio(y[1024:]).max()))
                print(summaries[-1],flush=True)
    a.write('tail_main',summaries)
    a.write('tail_range',tests)


if __name__=='__main__':
    run()
