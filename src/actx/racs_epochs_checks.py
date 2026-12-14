"""Z85c. Relearn the local calibration during both sky and full-field deletions."""
import numpy as np
from scipy.stats import t,hypergeom
from . import racs_epochs as m

b,s,a,q=m.b,m.s,m.a,m.q


def rotations():
    v=b.matched()
    one=b.r.reference()
    two=b.second()
    rows=[]
    for angle in [0.,-.5,.5,-1.,1.]:
        j,sep,back,near=b.d.match(v['index'],one,two,angle)
        w={**v,'back':back,'sep':sep,'p_near':near}
        w.update({'p_'+k:x[j] for k,x in two[1].items()})
        avg=np.sqrt(w['flux']*w['p_flux'])
        if angle==0.:
            np.testing.assert_array_equal(j,v['row'])
        for group in b.GROUPS:
            ok=np.logical_and.reduce(list(b.cuts(w,group).values()))
            for area in b.AREAS:
                mask=s.mask_area(v,area)
                h=ok&mask
                rows.append(dict(angle=angle,area=area,code=group,
                  reciprocal=(mask&back&(sep<=6.)).sum(),eligible=h.sum(),
                  bright=(h&(avg>=40.)&(avg<300.)).sum(),
                  faint=(h&(avg>=20.)&(avg<40.)).sum()))
    return rows


def centered(x,y,cell):
    z=np.column_stack([x,y])
    _,i=np.unique(cell,return_inverse=True)
    n=np.bincount(i)
    h=z-np.column_stack([np.bincount(i,w)/n for w in z.T])[i]
    p=x.shape[1]
    w,_,rank,_=np.linalg.lstsq(h[:,:p],h[:,p:],rcond=None)
    if rank!=p:
        raise ValueError('rank')
    return w[0]


def updated(x,d):
    a=x.copy()
    u=np.clip(d,-b.CAP,b.CAP)/.1
    a[:,0]=abs(u)
    a[:,1]=u
    return a


def measurements(tab):
    return tab.y[:,[tab.names.index(k) for k in ['site','site_on','site_off','reject']]]


def summary(meta,term,value,delete):
    se=np.std(delete)*np.sqrt(len(delete)-1.)
    half=t.isf(.0125,len(delete)-1)*se
    return dict(**meta,term=term,value=value,se=se,low=value-half,high=value+half,
                min_delete=min(delete),max_delete=max(delete))


def structure(v,group):
    i,c,n,w=b.calibrated(v,group)
    f=v['avg'][i]
    ref=i[(f>=20.)&(f<500.)]
    return b.geometry(v),ref,v['lr'][:,None]


def jackknife(v,tab,radio,meta,out):
    xyz,ref,lr=radio
    i=tab.index
    y=measurements(tab)
    full=centered(tab.x,y,tab.cell)
    for kind,step in [('sky',k) for k in s.GRID]+[('field',(0,0)),('tile',(0,0))]:
        region=s.s.region(v['ra'],*step) if kind=='sky' else v['p_field' if kind=='field' else 'tile']
        ids=np.unique(region[i])
        simple=q.regression(tab.x,y,tab.cell,region[i])
        np.testing.assert_allclose(simple.value,full,atol=1.e-11)
        np.testing.assert_array_equal(simple.parent,ids)
        sample=[]
        base=dict(**meta,kind=kind,width=step[0],offset=step[1],regions=len(ids))
        for k,j in enumerate(ids):
            keep=region[i]!=j
            ref_j=ref[region[ref]!=j]
            z,c,w=b.local(xyz,i[keep],ref_j,lr)
            valid=c>=20
            delta=lr[i[keep],0]-z[:,0]
            x=updated(tab.x[keep],delta)
            y0=centered(x[valid],y[keep][valid],tab.cell[keep][valid])
            sample.append(y0)
            out['delete'].append(dict(**base,region=j,removed=(~keep).sum(),lost=(~valid).sum(),
                fixed=simple.delete[k,0],value=y0[0],max_change=abs(delta[valid]-tab.delta[keep][valid]).max()))
        d=np.asarray(sample)
        np.testing.assert_allclose(d[:,0],d[:,1]-d[:,2],atol=1.e-10)
        for k,name in enumerate(['site','site_on','site_off','reject']):
            out['grid'].append(dict(**summary(base,name,full[k],d[:,k]),fixed_se=simple.se[k]))


def same_field(v,tab,radio):
    xyz,ref,lr=radio
    field=v['p_field']
    i=tab.index
    shift=np.full(len(i),np.nan)
    for j in np.unique(field[i]):
        sub=field[i]==j
        z,n,w=b.local(xyz,i[sub],ref[field[ref]==j],lr,minimum=10,radius=5.)
        shift[sub]=z[:,0]
    return lr[i,0]-shift


def field_tests(v,tab,radio,meta,out):
    xyz,ref,lr=radio
    i=tab.index
    delta=same_field(v,tab,radio)
    # Median absolute deviation of other fluxes around the target's radio-only local median.
    from scipy.spatial import cKDTree
    chord,j=cKDTree(xyz[ref]).query(xyz[i],k=51)
    idx=ref[j]
    use=(idx!=i[:,None])&(b.d.arcsec(chord)<=18000.)
    use&=np.cumsum(use,axis=1)<=50
    med=np.nanmedian(np.where(use,lr[idx,0],np.nan),axis=1)
    np.testing.assert_allclose(lr[i,0]-med,tab.delta,atol=1.e-12)
    scatter=np.nanmedian(np.where(use,abs(lr[idx,0]-med[:,None]),np.nan),axis=1)
    field=v['p_field'][i]
    flux=np.searchsorted(s.EDGES['main'],v['avg'][i],side='right')-1
    cell=field*10+flux
    y=measurements(tab)
    extra=np.column_stack([v[k][i] for k in ['wide','p_wide','sep','noise','p_noise','p_radius',
                                             'p_beam1','p_beam2','p_axis','p_random']])
    # PSF is field-specific. Drop it in the within-field design.
    small=extra[:,[0,1,2,3,4,5,8,9]]
    x=tab.x
    choices={'field':(x,cell),'local':(updated(x,delta),tab.cell),
             'shape':(np.c_[x,extra,scatter],tab.cell),
             'joint':(np.c_[x,small,scatter],cell),
             'scatter':(np.c_[scatter/.01,x[:,2:]],tab.cell),
             'median':(np.c_[med/.01,x[:,2:]],tab.cell)}
    for k,d in [('trim30',.30),('trim20',.20),('trim10',.10)]:
        w=x.copy()
        w[abs(tab.delta)>=d]=np.nan
        choices[k]=(w,tab.cell)
    for name,(u,c) in choices.items():
        keep=np.isfinite(u).all(axis=1)
        stats=q.regression(u[keep],y[keep],c[keep],field[keep])
        tag=dict(**meta,case=name,kept=keep.sum(),fields=len(stats.parent))
        for k,tname in enumerate(['site','site_on','site_off','reject']):
            out['fields'].append(summary(tag,tname,stats.value[k],stats.delete[:,k]))


def null(flag,y,cell):
    """Conditional law of the number of successes among high-disagreement rows."""
    y=np.asarray(y)
    if not np.isin(y,[0.,1.]).all() or not np.isin(flag,[0.,1.]).all():
        raise ValueError('binary margins')
    _,i=np.unique(cell,return_inverse=True)
    count=np.bincount(i)
    n=np.bincount(i,weights=flag).astype(int)
    s=np.bincount(i,weights=y).astype(int)
    pmf=np.ones(1)
    for m,a,c in zip(count,n,s,strict=True):
        u=hypergeom.pmf(np.arange(min(a,c)+1),m,c,a)
        pmf=np.convolve(pmf,u)
    mean=(n*s/count).sum()
    hits=int(flag@y)
    np.testing.assert_allclose([pmf.sum(),pmf@np.arange(len(pmf))],[1.,mean],atol=1.e-11)
    return hits,mean,pmf[hits:].sum()


def discrete(v,tab,meta,out):
    i=tab.index
    x=abs(tab.delta)
    keep=(x>=.10)|(x<.05)
    flag=(x[keep]>=.10).astype(int)
    y=measurements(tab)[keep]
    field=v['p_field'][i][keep]
    cell=field*10+np.searchsorted(s.EDGES['main'],v['avg'][i][keep],side='right')-1
    mu,counts,w,weight=q.overlap(flag,y,cell)
    valid=counts.min(axis=1)>0
    stats=q.regression(flag,y,cell,field)
    np.testing.assert_allclose(stats.value,mu[1]-mu[0],atol=1.e-10)
    hits,expected,p=null(flag,y[:,1],cell)
    np.testing.assert_allclose((hits-expected)/w.sum(),stats.value[1],atol=1.e-10)
    # Cells nested in field. A whole-field deletion reduces both weighted sums.
    support=weight>0.
    tag=dict(**meta,retained=len(y),n_high=flag.sum(),n_low=(1-flag).sum(),
             supported=counts[valid].sum(),high_used=counts[valid,1].sum(),
             low_used=counts[valid,0].sum(),cells=valid.sum(),mass=w.sum(),
             fields=len(np.unique(field[support])),hits=hits,expected=expected,upper=p)
    for k,name in enumerate(['site','site_on','site_off','reject']):
        out['tail'].append(dict(**summary(tag,name,stats.value[k],stats.delete[:,k]),
                     calm=mu[0,k],active=mu[1,k]))


def run():
    out={k:[] for k in ['rotation','delete','grid','fields','tail']}
    out['rotation']=rotations()
    v,z=a.collect()
    w=s.scene(v,z)
    for group in b.GROUPS:
        radio=structure(v,group)
        cal=s.calibration(v,group)
        for area in b.AREAS:
            tab=s.build(v,w,cal('main'),group,area)
            meta=dict(code=group,area=area,n=len(tab.ra))
            field_tests(v,tab,radio,meta,out)
            discrete(v,tab,meta,out)
            jackknife(v,tab,radio,meta,out)
            print(meta,'checked',flush=True)
    for key,rows in out.items():
        b.write('checks_'+key,rows)
    for k in out['tail']:
        if k['term']=='site_on':
            print(k,flush=True)


if __name__=='__main__':
    run()
