"""Z123. Sensitivity to location with a refit after each paired deletion."""
import numpy as np
from . import act_filter_stack as s

a,f,k,e,q=s.a,s.f,s.k,s.e,s.q
NAMES=['white']+['band'+str(j) for j in k.BANDS]
SCORES=[*NAMES,'worst','narrow']


def scores(where,y,threads=3):
    z=k.gram(where,y,threads=threads)
    b=k.ratio(k.bands(z))
    c=k.ratio(z[k.FIRST:-1])
    peak=k.summarize(z,k.FIRST)
    return np.r_[b,b.max(),c.max()],peak


def refits(v,env):
    count,train,test,grids=q.trials(v)
    mat=q.weights(train,env)[0][:,0]
    return mat.reshape(len(count),f.FOLDS,-1),grids


def analyze(data,area,j,env):
    label=a.MAPS[j]
    v=f.panel(data,area,j)
    layout=s.frame(data,area,v)
    coef,grids=refits(v,env)
    archive,power=s.r.tables(area,label)
    np.testing.assert_allclose(coef[0],archive[:,0],rtol=1.e-10,atol=1.e-11)
    base=layout.values(coef[0])
    point,init=scores(*layout.inputs(base,'main'))
    key=dict(area=area,layer=label)
    deleted=[]
    tab=[]
    for width,phase,sl,blocks,lost in grids:
        ids=f.s.s.region(v.ra,width,phase)
        header=dict(**key,width=width,phase=phase)
        results=[]
        for h,block in enumerate(blocks):
            keep=ids!=block
            if np.sum(~keep)!=lost[h]:
                raise ArithmeticError('block count')
            y=layout.values(coef[sl.start+h])
            val,peak=scores(*layout.inputs(y,'main',keep))
            delta=0.
            if width==6:
                old=scores(*layout.inputs(base,'main',keep))[0]
                delta=np.max(abs(val[:-1]-old[:-1]))
            else:
                delta=np.nan
            deleted.append(dict(**header,block=block,lost=lost[h],change=delta,
                         widest=peak['length'],peak_degree=peak['degree'],floor=peak['floor'],
                         **dict(zip(SCORES,val,strict=True))))
            results.append(val)
        z=np.array(results)
        df=len(z)-1
        se=np.sqrt(df)*np.log(z).std(axis=0)
        for index,name in enumerate(SCORES):
            tab.append(dict(**header,term=name,blocks=len(z),bound=point[index],
                       se_log=se[index],minimum=z[:,index].min(),maximum=z[:,index].max(),
                       fail=(z[:,index]>=1.).sum()))
    return tab,deleted


def run():
    data=a.collect()
    grid=[]
    deleted=[]
    for area in f.AREAS:
        sites=e.geometry(data,area)
        for limit in e.SEGMENTS:
            env=e.constraints(sites,limit)
            for j,label in enumerate(a.MAPS):
                if e.STAR[label]==limit:
                    tab,detail=analyze(data,area,j,env)
                    grid+=tab
                    deleted+=detail
                    print(area,label,'deletions',len(detail),
                       'largest broad',max(v['worst'] for v in detail),
                       'narrow',max(v['narrow'] for v in detail),flush=True)
    a.write('stack_grid',grid)
    a.write('stack_delete',deleted)


if __name__=='__main__':
    run()
