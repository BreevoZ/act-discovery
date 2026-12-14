"""Z39. Propagate the CAR seam correction into Z31 and Z38 without touching their archives."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from . import translation_extract as ex,coverage_stats as s
from .compact import write_csv

p,c,e,t,v=ex.p,ex.c,ex.e,ex.t,s.v
old=s.old.s


def update(z,item,j):
    for k in z:
        z[k][j]=item[k]


def rebuild(inputs,cat,tab,ref,block):
    xy=e.cell.cluster_xy(inputs[0],cat.xy)
    tree=cKDTree(cat.xy)
    det=list(e.detection(inputs,cat))
    ids=tab.groupby('block').indices
    result=[]
    for b in block:
        z1=p.region(inputs,xy,cat,tree,ref,tab,ids,b,True)
        z2=e.region(inputs,xy,det,ref,tab,ids,b,True)
        e.validate(p.stack([z2]),p.stack([z1]))
        result.append((z1,z2))
    return result


def z31(data):
    lines=[]
    for case in ['main','strict']:
        k=old.keep(data,case)
        est=old.m.fit(old.get(data,case,k))
        for key in old.MAIN:
            val,u,_=old.mode(est,key)
            point=s.old.trace(val)
            score=s.old.trace(u)
            for j,field in enumerate(p.FIELDS):
                for h,label in enumerate(p.FILTERS):
                    lines.append(dict(case=case,field=field,window=key,filter=label,
                        groups=len(u),value=point[h,j],se=s.scale(score[:,h,j])))
    return pd.DataFrame(lines)


def z38(z):
    net={}
    for area in e.AREAS:
        b,raw=v.select(z,area)
        net[area]=b,tuple(v.contrast(w) for w in v.estimate(v.parts(raw)))
    return pd.DataFrame(s.grouped(net))


def compare(pre,after):
    out=pre.copy()
    for name in pre:
        if name in ['value','se','t','p','holm','peak']:
            out['corrected_'+name]=after[name]
        else:
            np.testing.assert_array_equal(pre[name],after[name])
    out['difference']=out.corrected_value-out.value
    out['shift_se']=out.difference/out.se
    print('largest response change in original SE',abs(out.shift_se).max(),flush=True)
    return out


def run():
    cat=p.d.cp.Catalogs.read()
    parent=p.collect(read_only=True)
    z,_=e.collect(read_only=True)
    before=z31(parent)
    checks=z38(z)
    catalog=parent['block']
    p.s.verify()
    with p.s.so.ilc_cov.strips() as inputs:
        a,idx,ref=t.assemble(inputs[0],z)
        changed=ex.seam.attach(inputs,a)
        add=changed.loc[changed.recovered].copy()
        np.testing.assert_array_equal(np.bincount(add.list_id.values,minlength=3),[3,11,3])
        blocks=np.unique(add.block)
        if len(blocks)!=3:
            raise ValueError('unexpected changes')
        affected=a.loc[a.fixed&a.block.isin(blocks)].reset_index(drop=True)
        del idx,a
        new=rebuild(inputs,cat,affected,ref,blocks)
        add['coverage']=0.
        for block,(first,second) in zip(blocks,new):
            j=int(np.flatnonzero(catalog==block)[0])
            take=add.block.eq(block)
            tab=add[take]
            pos,d,raw=ex.mt.patch(inputs[0],inputs[3],tab.ra.values,tab.dec.values,tab.chi.values)
            refmask=np.stack([ex.mt.direct(x,distance,d,raw) for x,distance in zip(pos,tab.chi.values)])
            test=ex.mt.evaluate(pos,tab.chi.values,d,raw)
            np.testing.assert_allclose(test,refmask,atol=1.e-12,rtol=1.e-12)
            np.testing.assert_array_equal(test[:,[0,2]],1.)
            f=test[:,ex.mt.DIM]
            add.loc[take,'coverage']=f
            for i,cut in enumerate([.8,.95]):
                extra=np.bincount(tab.list_id.values[f>=cut],minlength=3)
                np.testing.assert_array_equal(first['n'][i],parent['n'][j,i]+extra)
            update(parent,first,j)
            update(z,second,j)
    e.validate(z,parent)
    out=compare(before,z31(parent))
    tests=compare(checks,z38(z))
    for key,frame in [('centers',add.sort_values('id')),('pair',out),('coverage',tests)]:
        write_csv(c.OUT/('seam_'+key+'.csv'),frame)
    print(out[(out.field=='y4')&(out.window=='near_minus_far')].to_string(index=False))


if __name__=='__main__':
    run()
