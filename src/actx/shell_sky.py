"""Z19. External versus internal velocity predictions, keeping shared regional scores."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import shell_optics as so
from .cmass_moments import merge_blocks,GEO
from .compact import write_csv
from .inference import holm,group_sum
from .velocity_magnitude import sign_test

d=so.d
POOLS={'red':['red_low','red_high'],'reverse':['boss_low','blue_high']}
FIELD=d.FIELDS+['B_minus_T']
PARTIAL={'remove_even':['cross_even'],'remove_both':['cross_even','own_even'],'remove_old':['old']}
PAIRED=['own_primary','old','cross_full','cross_outer','cross_raw']+list(PARTIAL)
GRID=d.BASIS[:32]
LABELS=so.LABELS+list(PARTIAL)+GRID
BASE='cross_primary'
B=LABELS.index(BASE)
TAGS=list(d.SAMPLES)+list(POOLS)


def project(g,b,x):
    """Orthogonal complement in the metric of the measured design."""
    h=x.T@g@x
    if np.linalg.eigvalsh(h).min()<=1.e-10*np.linalg.eigvalsh(h).max():
        raise ArithmeticError('uncalibrated partial fit')
    a=b-x@np.linalg.solve(h,x.T@g@b)
    np.testing.assert_allclose(x.T@g@a,0.,atol=1.e-7)
    return a


def coefficients(g,n):
    col={name:so.MATRIX[:,i] for i,name in enumerate(so.LABELS)}
    for name,keys in PARTIAL.items():
        col[name]=project(g,col[BASE],np.column_stack([col[k] for k in keys]))
    for key in GRID:
        col[key]=d.vector(key)
    a=np.column_stack([col[key] for key in LABELS])
    den=np.sum(a*(g@a),axis=0)
    valid=den>n*1.e-18
    if (den<-n*1.e-10).any() or not all(valid[LABELS.index(k)] for k in [BASE]+PAIRED):
        raise ArithmeticError('unexpected degeneracy')
    a*=np.sqrt(np.divide(float(n),den,where=valid,out=np.zeros_like(den)))
    np.testing.assert_allclose(((g@a)*a).sum(axis=0),valid*n,atol=1.e-7)
    return a,valid


def reduce(z):
    co,ok=zip(*(coefficients(g,n) for g,n in zip(z['gram'][:,0],z['nt'][:,0])))
    co=np.stack(co)
    n=z['nt'][:,:,None]*np.array(ok)[:,None,:]
    x=z['total']
    value=np.einsum('bcp,bmcfr->bmpfr',co,x,optimize=True)
    value=np.concatenate([value,value[:,:,:,0:1]-value[:,:,:,1:2]],axis=3)
    # Compare cross and same-catalog amplitudes to direct normalized moments.
    rms,valid,gram=so.normalize(z)
    np.testing.assert_array_equal(valid,np.array(ok)[:,:len(so.LABELS)])
    for kind in [BASE,'own_primary']:
        j=so.LABELS.index(kind)
        ref=np.einsum('c,bmcfr->bmfr',so.MATRIX[:,j],x)/rms[:,None,j,None,None]
        np.testing.assert_allclose(value[:,:,j,:-1],ref,atol=1.e-8)
    return z['block'],n,value


def pool(inputs):
    ids=np.concatenate([b for b,n,t in inputs])
    return (np.unique(ids),group_sum(np.concatenate([n for b,n,t in inputs]),ids),
            group_sum(np.concatenate([t for b,n,t in inputs]),ids))


def load():
    parts={name:reduce(z) for name,z,info in d.collect()}
    for key,names in POOLS.items():
        parts[key]=pool([parts[k] for k in names])
    return parts


def stats(n,x):
    """Contributions can share cells across target populations."""
    if n.ndim!=2 or x.shape[:2]!=n.shape or (n<0).any() or not np.isfinite(x).all():
        raise ValueError('invalid cells')
    npos=(n>0).sum(axis=0)
    if npos.min()<5:
        raise ValueError('geographic support')
    den=n.sum(axis=0)
    y=x.sum(axis=0)/den[:,None,None]
    sc=(x-n[:,:,None,None]*y)/den[None,:,None,None]
    np.testing.assert_allclose(sc.sum(axis=0),0.,atol=1.e-10)
    return y,sc


def output(name,z,tables):
    block,n,x=z
    for m,mask in enumerate(d.MASKS):
        den=n[:,m]
        a,sc=stats(den,x[:,m])
        # Changes compare the original weights against specified alternatives on the same targets.
        for kind,labels,ix in [('value',LABELS,range(len(LABELS))),
                               ('change',PAIRED,[LABELS.index(v) for v in PAIRED])]:
            for key,i in zip(labels,ix):
                g=(den[:,i]>0).sum()
                h=den[:,i].sum()
                if kind=='change':
                    np.testing.assert_array_equal(den[:,i],den[:,B])
                y=a[i] if kind=='value' else a[i]-a[B]
                u=sc[:,i] if kind=='value' else sc[:,i]-sc[:,B]
                se=np.sqrt(g/(g-1))*np.linalg.norm(u,axis=0)
                t=y/se
                p=2.*student.sf(abs(t),g-1)
                for f,field in enumerate(FIELD):
                    if key in GRID and (m or field not in ('B','tsznull','y4')):
                        continue
                    for r,radius in enumerate(d.RADII):
                        if key in GRID and r>=2:
                            continue
                        data=dict(sample=name,mask=mask,kind=kind,proxy=key,field=field,radius=radius,
                                  n=h,regions=g,value=y[f,r],se=se[f,r],t=t[f,r],p=p[f,r],
                                  upper=p[f,r]/2. if t[f,r]>=0. else 1.-p[f,r]/2.)
                        tables['grid' if key in GRID else 'profiles'].append(data)
        for i,k in enumerate(block):
            row=dict(sample=name,mask=mask,block=k,targets=den[i,B])
            for label in [BASE,'own_primary','cross_even','perm','remove_both']:
                j=LABELS.index(label)
                for f in [0,1,3]:
                    row[f'{label}_{FIELD[f]}']=x[i,m,j,f,0]
            tables['scores'].append(row)
        geography(name,mask,block,den[:,B],x[:,m,B],tables)


def geography(name,mask,block,n,x,tables):
    raw=x[:,[0,1,-1],:2].reshape(len(n),-1)
    labels=[(FIELD[i],r) for i in [0,1,-1] for r in d.RADII[:2]]
    val=raw.sum(axis=0)/n.sum()
    for width,offset in GEO:
        h=merge_blocks(block,width,offset)
        y=group_sum(raw,h)
        d1=group_sum(n,h)
        use=d1>0
        y,d1=y[use],d1[use]
        g=len(y)
        err=np.linalg.norm(y-d1[:,None]*val,axis=0)/n.sum()*np.sqrt(g/(g-1))
        t=val/err
        up,both=sign_test(y,65535 if width==6 else 8191,8611554)
        deleted=(y.sum(axis=0)-y)/(d1.sum()-d1[:,None])
        for i,(field,r) in enumerate(labels):
            tables['geography'].append(dict(sample=name,mask=mask,field=field,radius=r,
                width=width,offset=offset,n=n.sum(),regions=g,value=val[i],se=err[i],t=t[i],
                upper=student.sf(t[i],g-1),p=2.*student.sf(abs(t[i]),g-1),
                sign_upper=up[i],sign=both[i],delete_min=deleted[:,i].min(),delete_max=deleted[:,i].max()))


def differences(parts):
    a=parts['red_high']
    b=parts['red_low']
    blocks=np.unique(np.r_[a[0],b[0]])
    def calc(item):
        k,n,x=item
        d0=n[:,0,B]
        y=x[:,0,B]
        r=y.sum(axis=0)/d0.sum()
        u=np.zeros((len(blocks),*r.shape))
        u[np.searchsorted(blocks,k)]=(y-d0[:,None,None]*r)/d0.sum()
        return r,u
    high,u=calc(a)
    low,v=calc(b)
    n=len(blocks)
    err=np.linalg.norm(u-v,axis=0)*np.sqrt(n/(n-1))
    rows=[]
    for j,f in enumerate(FIELD):
        for k,r in enumerate(d.RADII):
            d1=(high-low)[j,k]
            t=d1/err[j,k]
            rows.append(dict(comparison='high_minus_low_LRG',field=f,radius=r,regions=n,
                        value=d1,se=err[j,k],t=t,p=2.*student.sf(abs(t),n-1)))
    return rows


def run():
    parts=load()
    tables={key:[] for key in ['profiles','scores','grid','geography']}
    for name in TAGS:
        output(name,parts[name],tables)
    tables['difference']=differences(parts)
    t=pd.DataFrame(tables['profiles'])
    selected=(t['mask']=='main')&(t.proxy==BASE)&(t.kind=='value')&(t.radius==1.5)
    primary=selected&t['sample'].isin(POOLS)&t.field.isin(['B','tsznull'])
    if primary.sum()!=4 or not np.isfinite(t.t).all():
        raise ValueError('primary family or covariance')
    t.loc[primary,'adjusted']=holm(t.loc[primary,'upper'].values)
    tables['profiles']=t
    for key,rows in tables.items():
        write_csv(d.OUT/f'shell_{key}.csv',pd.DataFrame(rows))
    print(t[selected&t.field.isin(['B','tsznull','B_minus_T'])].round(6).to_string(index=False))


if __name__=='__main__':
    run()
