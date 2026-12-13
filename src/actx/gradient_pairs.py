"""Z3b. Spectral contrasts, weak-denominator sets, regional pooling and chart errors."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .gradient_stats import table,moments,groups,OUT,PRIMARY,PIVOT,FEATURES
from .ratios import fieller
from .compact import write_csv
from .edge_profile import covariance

COMPARE=[('Y','B'),('Y','T'),('qB','B'),('qT','T'),('Y','qB'),('Y','qT'),('B','T'),
         ('C','B'),('C','qCT')]


def spectral(cells):
    f=cells[['block','n']+FEATURES].copy()
    f[FEATURES]=f[FEATURES].values*f.n.values[:,None]
    f=f.groupby('block',as_index=False).sum()
    n=f.n.values
    y,S,V=moments(f[FEATURES].values,n)
    for lab,g in groups(S,f.block.values):
        cov=covariance(g)
        for a,b in COMPARE:
            i,j=FEATURES.index(a),FEATURES.index(b)
            z=y[[i,j]]
            R=cov[np.ix_([i,j],[i,j])]
            kind,L,U=fieller(*z,R,len(g))
            ratio=z[0]/z[1]
            yield 'ratio',dict(first=a,second=b,n=n.sum(),**lab,groups=len(g),
                   first_value=z[0],second_value=z[1],ratio=ratio,interval=kind,lower=L,upper=U,
                   r=R[1,0]/np.sqrt(R[0,0]*R[1,1]))
        for i,k in enumerate(FEATURES):
            e=np.sqrt(cov[i,i])
            yield 'union',dict(field=k,n=n.sum(),**lab,groups=len(g),mean=y[i],
                     se=e,t=y[i]/e,p=2.*student.sf(abs(y[i]/e),len(g)-1))


def charts(fine,cells):
    for tag in PIVOT:
        d=fine[(tag,PRIMARY)]
        a=cells[cells.survey==tag].sort_values('block')
        n=d['n']
        np.testing.assert_equal(a.n.values,n)
        np.testing.assert_equal(a.block.values,d['block'])
        v=(d['v'][:,0]-d['v'][:,1]).real
        base=n[:,None]*a[FEATURES].values
        y,S,V=moments(v-base,n)
        m,s,W=moments(base,n)
        for i,k in enumerate(FEATURES):
            shift=V[i,i]**.5
            e=W[i,i]**.5
            yield dict(survey=tag,field=k,n=n.sum(),main=m[i],se=e,difference=y[i],
                       difference_se=shift,shift_sigma=y[i]/e,scatter=shift/e)


def main(fine=None):
    cells=pd.read_csv(OUT/'gradient_cells.csv')
    out={}
    for tag in [*PIVOT,'joint']:
        f=cells if tag=='joint' else cells[cells.survey==tag]
        for name,row in spectral(f):
            out.setdefault(name,[]).append(dict(survey=tag,**row))
    out['charts']=list(charts(table('fine') if fine is None else fine,cells))
    for name,values in out.items():
        z=pd.DataFrame(values)
        write_csv(OUT/f'gradient_{name}.csv',z)
        if name=='union':
            print(z[(z.survey=='joint')&(z.width==6.)].round(6).to_string(index=False))
        if name=='charts':
            print('maximum chart shift',abs(z.shift_sigma).max(),z.scatter.max())


if __name__=='__main__':
    main()

