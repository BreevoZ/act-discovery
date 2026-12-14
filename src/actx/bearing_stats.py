"""Z40. Conditional orientation predictions, paired residuals and fixed-separation checks."""
import numpy as np
import pandas as pd
from . import bearing_model as b
from .inference import group_sum,holm
from .compact import write_csv
from .ratios import fieller

m,t,x,a,s=b.m,b.t,b.x,b.a,b.s
FILES=['audit','fields','primary','ratios','references','matrix','angles']


def audit(z):
    for j,key in enumerate(z['block']):
        for i,cat in enumerate(['ACT','eRASS1']):
            nt,nv,err,split=z['audit'][j,i]
            line=dict(cell=key,survey=cat,queries=int(nt),direct=int(nv),
                    error=err,partial=int(split))
            line.update(zip(['optical','denominator','references','products'],z['checks'][j]))
            for k,name in enumerate(['compatible','incompatible']):
                label=(0 if k==0 else 2) if i==0 else 3+k
                for r in range(x.RINGS):
                    line[name+'_'+str(int(x.EDGES[r]))]=z['pairs'][j,label,r]
            yield line


def fields(area,y,u,angular=False):
    groups=len(u)
    for j,design in enumerate(m.NAMES):
        if design not in ['main','strict','local','change','mix']:
            continue
        for k,window in enumerate(m.WIN):
            if (angular or design not in ['local','main']) and window!='near_minus_far':
                continue
            for f,name in enumerate(t.FIELDS):
                if name not in a.select_fields(area):
                    continue
                for i,projection in enumerate(b.PROJ):
                    if angular and (design not in ['local','main'] or projection not in [
                              'same_zero','same_moved','same_extra','coupling_zero',
                              'coupling_moved','coupling_extra']):
                        continue
                    for r,label in enumerate(b.PARTS):
                        meta=dict(area=area,groups=groups,design=design,window=window,field=name,
                                  projection=projection,part=label)
                        for band in range(x.RINGS if angular else 1):
                            idx=((band,) if angular else ())+(j,k,f,i,r)
                            score=u[(slice(None),)+idx]
                            if angular:
                                meta['inner']=x.EDGES[band]
                                meta['outer']=x.EDGES[band+1]
                            yield dict(**meta,**s.inference(y[idx],score))


def matrix(area,y,u):
    se=s.scale(u)
    for k,design in enumerate(m.NAMES):
        if design not in ['main','local']:
            continue
        for f in ['matched','clean','other']+(['xmatch','xother'] if area=='west' else []):
            for i,gate in enumerate(m.OFFSETS):
                for j,tag in enumerate(m.OFFSETS):
                    for r,label in enumerate(b.PARTS):
                        idx=i,k,2,m.column(f)+1+j,r
                        yield dict(area=area,groups=len(u),design=design,field=f,gate=gate,
                                  tag=tag,part=label,value=y[idx],se=se[idx])


def primary(blocks,y,u):
    point=b.primary(y)
    for width,offset in s.a.GEO:
        du=group_sum(u,s.a.merge_blocks(blocks,width,offset))
        meta=dict(width=width,offset=offset,groups=len(du))
        rows=[]
        for j,(field,design,projection) in enumerate(b.TESTS):
            idx=b.test_index(field,design,projection)
            val=y[idx]
            score=du[(slice(None),)+idx]
            cov=score.T@score*len(du)/(len(du)-1.)
            line=dict(**meta,field=field,design=design,projection=projection,
                      observed=val[0],predicted=val[1],observed_se=np.sqrt(cov[0,0]),
                      predicted_se=np.sqrt(cov[1,1]),correlation=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1]))
            rows.append(dict(**line,**s.inference(point[j],score[:,2])))
            if projection=='coupling_moved':
                kind,lo,hi=fieller(val[1],val[0],cov[1::-1,1::-1],len(du))
                yield 'ratios',dict(**line,ratio=val[1]/val[0],interval=kind,left=lo,right=hi,
                    benchmark=kind=='bounded' and lo>=.8 and hi<=1.2)
        for row,q in zip(rows,holm(np.array([r['p'] for r in rows]))):
            yield 'primary',dict(**row,holm=q)


def finish(out):
    for key,rows in out.items():
        write_csv(s.OUT/('circle_'+key+'.csv'),pd.DataFrame(rows))


def run():
    z,prior=x.collect(read_only=True)
    out={k:[] for k in FILES}
    out['audit'].extend(audit(z))
    for area in t.CAPS:
        blocks,data,sep=b.terms(z,prior,area)
        baseline=b.baseline(data)
        parts=b.angular(data,sep)
        verify=b.validate(data,sep,baseline,parts)
        print('angular identity',area,verify)
        out['references'].append(dict(area=area,groups=len(blocks),**verify))
        out['fields'].extend(fields(area,*baseline[:2]))
        out['matrix'].extend(matrix(area,*baseline[2:]))
        out['angles'].extend(fields(area,*parts,angular=True))
        if area=='full':
            for name,row in primary(blocks,*baseline[:2]):
                out[name].append(row)
    print(pd.DataFrame(out['primary']).head(8).to_string(index=False))
    finish(out)


if __name__=='__main__':
    run()
