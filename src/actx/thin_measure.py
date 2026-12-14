"""Z35. Regional errors, identity allocation and paired comparisons at controlled retention."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import thin_transfer as t,member_stats as s
from .thin_enumeration import RATES
from .inference import holm,group_sum
from .compact import write_csv

m=t.m
NAMES=m.m.FIELDS
BASE=['base','weight','joint','remote','outside','short','large']
TABLES=['geometry','fit','signal','tests','pixel','derivative','contribution']


def audit(ref,z):
    for i,block in enumerate(ref.blocks):
        q=z['audits'][i]
        yield dict(block=block,pixels=z['pixels'][i,0],sources=z['support'][i],used=int(q[-1]),
            agree=int(q[0]),kernel_error=q[1],dense=int(q[2]),id_error=q[3],
            integral_error=q[4],pair_error=q[5],optical_error=q[6],
            near=z['pair'][i,0,0],far=z['pair'][i,0,1],
            projection_error=z['errors'][i,0],plane_error=z['errors'][i,1:].max(),
            shot=np.trace(z['shot'][i,0],axis1=1,axis2=2).sum(),
            overlaps=np.sum(z['which'][i]>=0),mean_max=abs(z['cov'][i]).max())


def effects(r,baseline,p):
    terms=['observed','shared','independent','residual','anchor','neighbor','distinct',
           'mean_anchor','mean_neighbor']
    out={k:r[k] for k in terms}
    if p<1.:
        extra=t.extra(p)
        out.update(change=r['shared']-baseline['shared'],
              refit=r['independent']-baseline['independent'],
              reuse=r['both']*extra,reuse_anchor=r['anchor']*extra,
              reuse_neighbor=r['neighbor']*extra)
        d=out['change']-out['refit']-out['reuse']
        np.testing.assert_allclose(d.value,0.,atol=2.e-12)
        np.testing.assert_allclose(d.score,0.,atol=2.e-12)
    return out


def grid(blocks,terms,wide=True):
    labels=list(terms)
    raw=np.stack([terms[k].score for k in labels],axis=1)
    for width,offset in s.geo.GEO:
        if width!=6 and not wide:
            continue
        grouped=group_sum(raw,s.geo.merge_blocks(blocks,width,offset))
        std=s.se(grouped)
        peak=abs(grouped).max(axis=0)
        for j,name in enumerate(labels):
            yield name,dict(width=width,offset=offset,groups=len(grouped)),std[j],peak[j]


def primary(term,p):
    return (term=='change' and p==.5) or (term=='neighbor' and p==1.)


def tables(key,model):
    full=None
    problem=model.problem
    rates=RATES[::-1] if key in BASE[:3] else [1.,.5]
    for p in rates:
        meta=dict(model=key,p=p)
        r,details=t.diagnose(model,p)
        if p==1.:
            full=r
            sol,org=t.f.diagnose(problem)
            np.testing.assert_allclose(sol.beta,details['beta'])
            np.testing.assert_allclose(r['shared'].value,org['prediction'])
            np.testing.assert_allclose(r['shared'].score,org['prediction_score'],atol=2.e-10)
        if key=='base' or p in (1.,.5):
            for row in t.check(model,p,r):
                yield 'derivative',dict(**meta,**row)
        terms=effects(r,full,p)
        yield 'fit',dict(**meta,dimension=problem.gram.shape[1],
              condition=details['condition'],eigmin=details['low'],eigmax=details['high'],
              training_se=s.se(details['training'])[0,1],
              fixed_se=s.se(r['shared'].score-details['training'])[0,1])
        for name,geo,err,peak in grid(problem.block,terms,key=='base'):
            value=terms[name].value
            for i,case in enumerate(m.CASES):
                for j,field in enumerate(NAMES):
                    if geo['width']!=6. and (i or field not in s.PRIMARY):
                        continue
                    row=dict(**meta,term=name,case=case,field=field,**geo,
                         value=value[i,j],se=err[i,j],peak=peak[i,j])
                    yield 'signal',row
                    if key=='base' and not i and field in s.PRIMARY and primary(name,p):
                        stat=value[i,j]/err[i,j]
                        yield 'tests',dict(**row,stat=stat,two=2.*student.sf(abs(stat),geo['groups']-1))

        gains={'gain':r['gain']}
        if p<1.:
            gains['change']=r['gain']-full['gain']
        for name,geo,err,peak in grid(problem.block,gains,key=='base'):
            for j,field in enumerate(NAMES):
                if geo['width']!=6 and field not in s.PRIMARY:
                    continue
                yield 'pixel',dict(**meta,term=name,field=field,**geo,
                    value=gains[name].value[j],se=err[j],peak=peak[j],
                    truth=details['power'][j],cross=details['cross'][j],pred=details['pred'][j])
        if key=='base' and p in [1.,.5]:
            center=model.raw-model.cov.sum(axis=1)
            mat=[problem.kernel,center[:,:,0],center[:,:,1]]
            mat.append(mat[0]-mat[1]-mat[2])
            for name,proj in zip(['independent','anchor','neighbor','distinct'],mat):
                v=np.einsum('gcd,gdf->cdf',proj,details['beta'])
                np.testing.assert_allclose(v.sum(axis=1),r[name].value,atol=5.e-11)
                for j,field in enumerate(NAMES):
                    for k,result in enumerate(v[0,:,j]):
                        z,x=divmod(k,m.R)
                        yield 'contribution',dict(**meta,term=name,case='main',field=field,
                            z0=t.f.ZS[z],z1=t.f.ZS[z+1],
                            r0=t.f.RADIUS[x-1] if x else 0.,r1=t.f.RADIUS[x],value=result)
        print('thin_transfer',key,p,'mean',r['shared'].value[0,1],flush=True)


def finish(records,stem):
    for key,rows in records.items():
        df=pd.DataFrame(rows)
        if key=='tests':
            family=df.groupby(['width','offset'])
            if not (family.size()==4).all():
                raise ValueError('four paired tests')
            df['holm']=family.two.transform(holm)
            print(df[df.width.eq(6)].to_string(index=False))
        if not np.isfinite(df.select_dtypes('number').values).all():
            raise ArithmeticError(key)
        write_csv(s.OUT/(stem+key+'.csv'),df)


def run():
    ref,z=m.collect()
    rows={key:[] for key in TABLES}
    rows['geometry']=list(audit(ref,z))
    for key in BASE:
        for name,row in tables(key,t.prepare(ref,z,key)):
            rows[name].append(row)
    finish(rows,'thin_transfer_')


if __name__=='__main__':
    run()
