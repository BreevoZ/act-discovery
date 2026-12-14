"""Z60. Compare geometric radio cuts without shifting stratum masses."""
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from . import companion_retention as r,radio_aperture_hits as p

d,m,rs=p.d,r.m,r.rs
FAMILY=[('all','y4','gap'),('D_change','y4','gap'),('A_change','y4','gap'),
        ('D_change','tsznull','gap'),('exchange','y4','mean'),('exchange','tsznull','mean')]
FIELDS=['ap','disk','annulus']
NAMES=d.MAPS+['cib4_minus_y4']


def inputs():
    q,s=d.selected()
    return q,s,d.collect(q),p.collect(q,s)


def frames(h,disk,annulus):
    base,joint=r.support(h,~(disk|annulus))
    group={'all':base,'D':r.support(base,~disk)[1],
           'A':r.support(base,~annulus)[1],'joint':joint}
    for t in group.values():
        np.testing.assert_equal(t.cells,base.cells)
        np.testing.assert_allclose(t.mass,base.mass,rtol=1.e-10)
    return group


def aggregates(group,y):
    """Two weighted linear sums in each sky block and cut."""
    totals={}
    for name,h in group.items():
        coeff=csr_matrix((h.weight,(2*h.block+h.arm,h.row)),shape=(2*len(h.cells),len(y)))
        x=coeff@y.reshape(len(y),-1)
        totals[name]=x.reshape((len(h.cells),2)+y.shape[1:])
    return totals


def extra(t):
    return dict(**t,D_change=t['D']-t['all'],A_change=t['A']-t['all'],
                  joint_change=t['joint']-t['all'],exchange=t['D']-t['A'])


def maps(z,j=d.MAIN):
    return np.ascontiguousarray(z[:,:,j,:])


def expand(x):
    # Derive compensated aperture and map differences after summation.
    both=np.concatenate([x,x[:,:,2:3]-x[:,:,:1]],axis=2)
    return np.concatenate([both[:,:,:,0:1]-both[:,:,:,1:2],both],axis=3)


def project(v):
    return np.stack([v[:,0],v[:,1],v[:,0]-v[:,1],.5*(v[:,0]+v[:,1])],axis=-1)


def profile(h,t,fields=FIELDS):
    rows=[]
    for stage,x in t.items():
        mean,err,loo=rs.summarize(h.mass,project(x))
        for i,name in enumerate(NAMES):
            for j,f in enumerate(fields):
                a,b,g,l=mean[i,j]
                e1,e2,e3,e4=err[i,j]
                rows.append(dict(stage=stage,map=name,field=f,near=a,near_se=e1,
                            projected=b,projected_se=e2,gap=g,gap_se=e3,mean=l,mean_se=e4,
                            gap_min=loo[:,i,j,2].min(),gap_max=loo[:,i,j,2].max(),
                            mean_min=loo[:,i,j,3].min(),mean_max=loo[:,i,j,3].max()))
    return rows


def targets(t):
    return np.column_stack([project(t[k][:,:,NAMES.index(name),0])[:,2 if a=='gap' else 3]
                        for k,name,a in FAMILY])


def inference(h,terms,width=6,offset=0):
    b=r.region(h.cells,width,offset)
    cells,_,t=rs.counts(b,np.column_stack([h.mass,terms]))
    mass,y=t[:,0],t[:,1:]
    mean,se,loo=rs.summarize(mass,y)
    pct=np.percentile(rs.bootstrap(mass,y,n=m.REPS),[.5,2.5,97.5,99.5],axis=0)
    pval=rs.sign(y/np.maximum(1.e-12,np.linalg.norm(y,axis=0)),n=m.SIGNS)
    adj=rs.holm(pval)
    out=[]
    for j,(k,name,label) in enumerate(FAMILY):
        out.append(dict(width=width,offset=offset,stage=k,map=name,term=label,
             blocks=len(cells),mass=mass.sum(),largest=mass.max()/mass.sum(),
             value=mean[j],se=se[j],lo_delete=loo[:,j].min(),hi_delete=loo[:,j].max(),
             reps=m.REPS,lo99=pct[0,j],lo95=pct[1,j],hi95=pct[2,j],hi99=pct[3,j],
             signs=m.SIGNS,p=pval[j],holm=adj[j]))
    return out

def compare(h,y,disk,annulus):
    group=frames(h,disk,annulus)
    t={k:expand(v) for k,v in extra(aggregates(group,y)).items()}
    return group,t


def block_rows(frame,t):
    rows=[]
    for stage in ('all','D','A','joint'):
        v=t[stage]
        for i,name in enumerate(d.MAPS):
            for b,c in enumerate(frame.cells):
                rows.append(dict(cell=c,mass=frame.mass[b],map=name,stage=stage,
                   near_disk=v[b,0,i,1],near_ring=v[b,0,i,2],projected_disk=v[b,1,i,1],
                   projected_ring=v[b,1,i,2]))
    return rows


def run():
    q,s,z,info=inputs()
    h=m.design(q,s)
    rows=[]
    samples=[]
    coarse=[]
    for j,radius in enumerate(d.RADII):
        disk,ann=p.flags(info,j)
        group,t=compare(h,maps(z,j),disk,ann)
        base=group['all']
        for k,v in dict(original=h,**group).items():
            samples.append(dict(radius=radius,stage=k,**v.info()))
        rows.extend(dict(radius=radius,**row) for row in profile(base,t))
        if j==d.MAIN:
            main=targets(t)
            test=inference(base,main)
            print(pd.DataFrame(test).to_string(index=False),flush=True)
            blocks=block_rows(base,t)
            for w,off in [(12,0),(12,6),(18,0),(18,9),(24,0),(24,12)]:
                coarse.extend(inference(base,main,w,off))
        del group,t
    for name,table in [('sample',samples),('profile',rows),('test',test),
                      ('coarse',coarse),('blocks',blocks)]:
        d.write(name,table)


if __name__=='__main__':
    run()
