"""Z77. Local linear discontinuities and broader declination gradients."""
import numpy as np
import pandas as pd
from scipy.stats import t
from . import radio_mosaic_sample as m

q,s,r=m.q,m.s,m.r
KEYS=['mosaic','field','major','same','size','alpha','flat','peak','rel_error']
PAIRS={'edge':[-38,-34],'placebo':[-36,-32],'extension':[-46,-42]}


def fit(z,response,x,strata,scale,keep=None):
    if keep is None:
        keep=np.ones(len(z.i),bool)
    group=s.region(z.ra[keep],*scale)
    h=q.regression(x[keep],response[keep],strata[keep],group)
    if 'alpha' in z.names:
        v=np.vstack([h.value,h.delete])
        i,j,k=[z.names.index(name) for name in ['alpha','peak','size']]
        np.testing.assert_allclose(v[:,i],v[:,j]-v[:,k],atol=1.e-10)
    return h


def step(z,edge,width,scale):
    u=z.dec-edge
    keep=(u>=-width)&(u<width)
    north=u>=0.
    # A slope change at a well-sampled boundary is allowed.
    x=np.column_stack([north,u,u*north,np.log(z.flux/50.)])
    model=fit(z,z.y,x,m.bins(z),scale,keep)
    return model,keep.sum()


def paired(models):
    """Equal boundary weight. Missing parent at one boundary leaves it unchanged."""
    groups=np.unique(np.concatenate([h.parent for h in models]))
    value=np.mean([h.value for h in models],axis=0)
    diff=np.zeros((len(groups),len(value)))
    for h in models:
        j=np.searchsorted(groups,h.parent)
        diff[j]+=h.delete-h.value
    return groups,value,value[None,:]+diff/len(models)


def summarize(item,models,names,out,selected):
    ids,theta,delete=paired(models)
    err=delete.std(axis=0)*np.sqrt(len(ids)-1.)
    for j,name in enumerate(names):
        if selected and name not in KEYS:
            continue
        width=t.isf(.025,len(ids)-1)*err[j]
        out.append(dict(**item,term=name,regions=len(ids),value=theta[j],se=err[j],
                    low=theta[j]-width,high=theta[j]+width,
                    min_delete=delete[:,j].min(),max_delete=delete[:,j].max()))


def boundaries(z,area,case,width,grid,out):
    results={}
    levels=m.PAIRS if area=='overlap' else m.SURVEY
    keys={**{str(k):[k] for k in levels},**PAIRS}
    for edge in levels:
        results[edge]=step(z,edge,width,grid)
    for label,edges in keys.items():
        if not all(x in results for x in edges):
            continue
        pairs=[results[k][0] for k in edges]
        item=dict(area=area,case=case,half=width,boundary=label,
                 n=sum(results[k][1] for k in edges),width=grid[0],offset=grid[1])
        summarize(item,pairs,z.names,out,grid!=(6,0))


def gradients(z,area,case,out):
    """Rise per 5 degrees. Isolate within-image and row-center terms."""
    dec=(z.dec+35.)/5.
    origin=(z.row+35.)/5.
    v=np.log(z.flux/50.)
    label=m.bins(z)
    _,tile=np.unique(z.tile,return_inverse=True)
    # In the image-fixed fit compare the same flux bin within each image.
    flux=label%len(z.edges)
    codes=tile*len(z.edges)+flux
    samples=[('total',[dec,v],label),('within',[dec-origin,v],label+1000*(-z.row)),
            ('image',[dec-origin,v],codes),('smooth',[dec,origin,v],label),
            ('row',[origin,dec,v],label)]
    # Compare common declination support in the two catalog constructions.
    keep=(z.dec>=-39.5)&(z.dec< -30.5)
    for term,x,strata in samples:
        mat=np.column_stack(x)
        for grid in r.a.GRID if case=='main' else r.a.GRID[:1]:
            h=fit(z,z.y,mat,strata,grid,keep)
            item=dict(area=area,case=case,mode=term,n=keep.sum(),width=grid[0],offset=grid[1])
            summarize(item,[h],z.names,out,grid!=(6,0))


def run():
    out={k:[] for k in ['step','trend','profile']}
    for area in m.AREAS:
        v=m.g.collect() if area=='overlap' else m.singles()
        cases=['main','compact','bright','single','many','core']
        if area=='overlap':
            cases.append('faint')
        for case in cases:
            z=m.sample(v,area,case)
            print(area,case,len(z.i),flush=True)
            out['profile'].extend(m.profile(z,area,case))
            gradients(z,area,case,out['trend'])
            for width in [1.5,1.,.75] if case=='main' else [1.5]:
                for grid in r.a.GRID if case=='main' and width==1.5 else r.a.GRID[:1]:
                    boundaries(z,area,case,width,grid,out['step'])
    t=pd.DataFrame(out['step'])
    print(t[(t.case=='main')&(t.half==1.5)&(t.width==6)&
            t.boundary.isin(PAIRS)&t.term.isin(KEYS)].to_string(index=False),flush=True)
    for key,records in out.items():
        m.write(key,records)


if __name__=='__main__':
    run()
