"""Z41d. Opposite displacements of the tag on the same and disjoint sets of cells."""
import numpy as np
from . import sweep_stats as a
from .inference import group_sum

b,x,s=a.b,a.x,a.s
ANGLES=np.sort(x.ARC[x.ARC>60])
AT=240
IDX=np.flatnonzero(ANGLES==AT)[0]
NEG,POS=[np.array([list(x.ARC).index(sign*u) for u in ANGLES]) for sign in [-1,1]]
MODES=['even','odd']
FOCUS=['west','full','complement']


def select(z,prior,area):
    if area!='complement':
        return b.select(z,prior,area)
    cells,data=b.select(z,prior,'full')
    west=x.m.select(prior,'west')[0]
    use=~np.isin(cells,west)
    np.testing.assert_equal(use.sum(),98)
    return cells[use],tuple(y[use] for y in data)


def sym(t):
    v=t[...,2]
    l,h=v[...,NEG],v[...,POS]
    return .5*np.stack([h+l,h-l],axis=-1)


def sample(area,blocks,data,all_cells):
    point,score,terms=b.measure(data)
    y,u,z=[sym(v) for v in (point,score,terms)]
    sel=all_cells[:,None]==blocks[None,:]
    np.testing.assert_array_equal(sel.sum(axis=0),1)
    meta=[]
    for i,d in enumerate(b.DESIGNS):
        for j,f in enumerate(b.FIELDS):
            for k,r in enumerate(ANGLES):
                for l,mode in enumerate(MODES):
                    idx=i,j,k,l
                    g=idx[:2]
                    part=point[g+(slice(None),2)]
                    meta.append(dict(area=area,groups=len(blocks),field=f,design=d,
                       arcmin=r,mode=mode,negative=part[NEG[k]],positive=part[POS[k]],
                       **s.inference(y[idx],u[(slice(None),)+idx])))
    raw=sel.astype(float)@z.reshape(len(z),-1)
    return meta,raw,(point,score,terms)


def focus(area,blocks,data,angles):
    j,k=b.DESIGNS.index('local'),b.FIELDS.index('clean')
    ix=[NEG[IDX],POS[IDX]]
    target=angles[0][j,k,ix,2]
    raw=angles[2][:,j,k,:,2][:,ix]
    score=angles[1][:,j,k,:,2][:,ix]
    np.testing.assert_allclose(raw.sum(axis=0),target,atol=1.e-12)
    short=b.reduce(data,np.eye(x.K)[ix])
    for width,off in s.a.GEO:
        labels=s.a.merge_blocks(blocks,width,off)
        rows=np.unique(labels)
        n=len(rows)
        du=group_sum(score,labels)
        a0=group_sum(raw,labels)
        cov=du.T@du*n/(n-1.)
        rho=cov[0,1]/np.sqrt(cov[0,0]*cov[1,1])
        val=b.fit(tuple(group_sum(v,labels) for v in short),1.-np.eye(n))[:,j,k,:,2]
        meta=dict(area=area,width=width,offset=off,groups=n)
        if width==6.:
            for i,g in enumerate(rows):
                yield 'cells',dict(**meta,cell=g,left_score=du[i,0],right_score=du[i,1],
                    left_term=a0[i,0],right_term=a0[i,1],left_leave=val[i,0],right_leave=val[i,1])
        for key,c in [('negative',[1.,0.]),('positive',[0.,1.]),('even',[.5,.5]),('odd',[-.5,.5])]:
            q=a0@c
            y=val@c
            yield 'opposite',dict(**meta,mode=key,correlation=rho,**s.inference(target@c,du@c),
                   minimum=y.min(),maximum=y.max(),effective=(q@q)**2/(q**4).sum(),
                   top_share=max(abs(q))/np.linalg.norm(q),jack=y.std()*np.sqrt(n-1.))


def run():
    z,old,_=x.collect(read_only=True)
    out=dict(symmetry=[],opposite=[],cells=[],joint=[])
    terms=[]
    meta=[]
    for area in FOCUS:
        cells,data=select(z,old,area)
        lines,raw,base=sample(area,cells,data,z['block'])
        meta.extend(lines)
        terms.append(raw)
        for label,row in focus(area,cells,data,base):
            out[label].append(row)
    a0=np.concatenate(terms,axis=-1)
    norm=np.linalg.norm(a0,axis=0)
    ref=a0/norm
    stat=ref.sum(axis=0)
    np.testing.assert_allclose(a0.sum(axis=0),[q['value'] for q in meta],atol=1.e-12)
    p,adj,details=b.s.probabilities(ref,stat,71)
    for i,row in enumerate(meta):
        out['symmetry'].append(dict(**row,scale=norm[i],u=stat[i],flip=p[i],adjusted=adj[i]))
        if row['arcmin']==240 and row['mode']=='even' and row['design']=='local' and row['field']=='clean':
            print(out['symmetry'][-1])
    out['joint'].append(dict(**details,tests=len(p),maximum=max(abs(stat)),p=adj.min()))
    a.finish(out)


if __name__=='__main__':
    run()
