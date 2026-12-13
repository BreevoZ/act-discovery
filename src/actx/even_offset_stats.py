"""Z24b. Regional contrasts within matched east and west offset supports."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import even_offsets as d
from .inference import holm,group_sum
from .cmass_moments import GEO,merge_blocks
from .compact import write_csv
from .shift_stream import max_test

SEED=913022
DRAWS=65535


def contrasts(mode):
    """Rows for displaced-only controls and for the central differences."""
    names=d.LABELS[mode]
    eye=np.eye(len(names))
    for i,name in enumerate(names):
        if i==0:
            yield 'center',name,eye[0]
        else:
            yield 'pair' if name.startswith('pair') else 'control',name,eye[i]
            if name in ('symmetric','quadratic') or name.startswith('pair'):
                yield 'excess',name,eye[0]-eye[i]


def design(data,j,mode):
    q=dict(zip(d.d.INFO,data['info'][:,j].T))
    den=q['exposure']
    nums=data['total'][:,j,:len(d.LABELS[mode])]
    count,cost,peak,weighted=data['qc'][:,j].T
    zero=den<1.e-9
    if (abs(nums[zero]).max(initial=0.)>1.e-6 or den.sum()<=0. or not np.isfinite(nums).all()):
        raise ArithmeticError('unusable region')
    den=np.where(zero,0.,den)
    nums=np.where(zero[:,None,None,None],0.,nums)
    D=den.sum()
    n=q['n'].sum()
    info=dict(n=int(n),sites=int(q['sites'].sum()),edges=int(q['pairs'].sum()),
              exposure=D,effective=D**2/q['energy'].sum(),peak=den.max()/D,
              unit=q['transport'].sum()/D,angle=q['angular'].sum()/D,
              n_offsets=count.sum()/n,mean_cost=cost.sum()/n,peak_cost=peak.max(),
              noise_ratio=np.sqrt(.5*weighted.sum()/q['energy'].sum()))
    return den,nums,info


def compute(data):
    designs=[design(data,j,mode) for j,(_,mode) in enumerate(d.CASES)]
    support=pd.DataFrame([dict(mask=mask,mode=mode,**ds[2]) for ds,(mask,mode) in zip(designs,d.CASES)])
    tables=[]
    maximum=[]
    for width,offset in GEO:
        h=merge_blocks(data['block'],width,offset)
        lines=[]
        tests=[]
        for (mask,mode),(den,nums,_) in zip(d.CASES,designs):
            geo=group_sum(den[:,None],h).ravel()
            m=(geo>0.).sum()
            if m<3:
                raise ValueError('few regions')
            for kind,name,coeff in contrasts(mode):
                total=np.einsum('j,ijrf->irf',coeff,nums)
                mu=total.sum(axis=0)/den.sum()
                scores=group_sum((total-den[:,None,None]*mu)/den.sum(),h)
                np.testing.assert_allclose(scores.sum(axis=0),0.,atol=1.e-10)
                se=np.linalg.norm(scores,axis=0)*np.sqrt(m/(m-1))
                if (se<=0.).any() or not np.isfinite(se).all():
                    raise ValueError('error estimates')
                for r,rad in enumerate(d.RADII):
                    for c,field in enumerate(d.FIELDS):
                        t=mu[r,c]/se[r,c]
                        lines.append(dict(mask=mask,mode=mode,kind=kind,name=name,width=width,offset=offset,
                             groups=m,field=field,radius=rad,value=mu[r,c],se=se[r,c],t=t,
                             p=2.*student.sf(abs(t),m-1),upper=student.sf(t,m-1)))
                        if kind=='control':
                            tests.append(scores[:,r,c]/se[r,c])
        tab=pd.DataFrame(lines)
        local=(tab['mask']=='usual')&(tab.kind=='excess')&tab['mode'].isin(['near','far'])&tab.field.isin(['B','T'])
        if local.sum()!=12 or len(tests)!=160:
            raise ValueError('families')
        tab.loc[local,'adjusted']=holm(tab.loc[local,'upper'].to_numpy())
        offs=tab[tab.kind=='control']
        index=offs.t.abs().idxmax()
        peak=offs.loc[index]
        draws=DRAWS if width==6 else 16383
        pmax,quant=max_test(np.column_stack(tests),offs.t.values,draws,SEED)
        tab.loc[offs.index,'max_p']=pmax
        maximum.append(dict(width=width,offset=offset,groups=peak.groups,draws=draws,tests=len(tests),
             mask=peak['mask'],mode=peak['mode'],name=peak['name'],field=peak.field,radius=peak.radius,t=peak.t,
             adjusted=pmax.min(),q50=quant[0],q90=quant[1],q95=quant[2],q99=quant[3]))
        tables.append(tab)
    return pd.concat(tables,ignore_index=True),pd.DataFrame(maximum),support


def run():
    t,m,h=compute(d.collect())
    for name,tab in [('values',t),('max',m),('support',h)]:
        write_csv(d.OUT/f'even_offsets_{name}.csv',tab)
    print(h.round(5).to_string(index=False))
    print(m.round(4).to_string(index=False))
    print(t[(t.width==6)&t.adjusted.notna()][['mode','name','field','radius','value','se','upper',
                                  'adjusted']].round(6).to_string(index=False))


if __name__=='__main__':
    run()
