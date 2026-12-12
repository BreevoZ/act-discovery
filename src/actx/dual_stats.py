"""W3f. Evaluate matched angular and radial interactions and remote line-of-sight tests."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .dual_fields import path,KEYS,SCALES,WEIGHTS,SETS
from .edge_estimate import TERMS,OUT,holm
from .edge_robust import KEYS as SELECTED,diff
from .edge_profile import vector,covariance,groups
from .edge_class_stats import describe


def read(tag):
    with np.load(path(tag)) as f:
        for k,v in dict(keys=KEYS,scales=SCALES,weights=WEIGHTS).items():
            np.testing.assert_equal(f[k],v)
        return {k:f[k] for k in f.files}


def main():
    rows=[]
    checks=[]
    gaps=[]
    details=[]
    influence=[]
    robust=[]
    for tag in SETS:
        f=read(tag)
        n=f['n']
        w=n/n.sum()
        for j,col in enumerate(WEIGHTS):
            for b in range(2):
                x=f['diagnostics'][:,:,j,b].max(axis=(0,1))
                checks.append(dict(survey=tag,weight=col,graph=['all','remote'][b],
                                  vertex=x[0],band=x[1],conservation=x[2],iterations=x[3]))
            for l,k in enumerate(KEYS):
                Y=f['signal'][:,:,j,:,l]
                V=f['variance'][:,:,j,:,l]
                key=dict(survey=tag,weight=col,radial=k)
                for a,name in enumerate(SCALES):
                    y=Y[:,:,a]
                    m,s=vector(y,w)
                    se=covariance(s).diagonal()**.5
                    err=np.sqrt((w*w)@V[:,:,a])
                    details.append(dict(**key,scale=name,**describe(y,n)))
                    influence.append(pd.DataFrame(s,columns=TERMS).assign(**key,scale=name,block=f['block']))
                    for i,term in enumerate(TERMS):
                        stat=m[i]/se[i]
                        test=col=='balanced' and k=='distant' and name in SELECTED[tag]
                        rows.append(dict(**key,scale=name,term=term,value=m[i],se=se[i],t=stat,
                                    p=2.*student.sf(abs(stat),len(w)-1),null_se=err[i],selected=test))
                        if test:
                            for grouping,H in groups(s[:,i,None],f['block']):
                                sd=np.sqrt(covariance(H)[0,0])
                                t=m[i]/sd
                                robust.append(dict(**key,scale=name,term=term,**grouping,groups=len(H),
                                                   sd=sd,t=t,p=2.*student.sf(abs(t),len(H)-1)))
                ix=[SCALES.index(s) for s in SELECTED[tag]]
                if k!='distant':
                    try:
                        z,h=diff(Y[:,:,ix].transpose(0,2,1),n)
                        gaps.append(dict(**key,valid=True,**z))
                    except ValueError:
                        gaps.append(dict(**key,valid=False))
    tab=pd.DataFrame(rows)
    assert tab.selected.sum()==12
    tab.loc[tab.selected,'holm']=holm(tab.loc[tab.selected,'p'].values)
    for name,v in dict(terms=tab,gaps=pd.DataFrame(gaps),moments=pd.DataFrame(details),
                       errors=pd.DataFrame(robust),scores=pd.concat(influence),checks=pd.DataFrame(checks)).items():
        v.to_csv(OUT/f'dualgraph_{name}.csv',index=False,float_format='%.12g')
    print(tab[tab.selected][['survey','scale','term','value','se','t','p','holm']].round(6).to_string(index=False))
    print(pd.DataFrame(gaps)[['survey','radial','weight','gap','se','t']].round(5).to_string(index=False))


if __name__=='__main__':
    main()
