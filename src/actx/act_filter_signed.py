"""Z118. Signed sensitivity through a transfer zero, with crossed geometries."""
import numpy as np
from . import act_filter_band as z

f,b=z.f,z.b
a=f.a


def sensitivity(r):
    if np.any(r['aperture']<=.01):
        raise ValueError('unstable reference')
    val=r['measured']/r['aperture']/np.sqrt(r['ratio'])
    np.testing.assert_allclose(val**2*np.exp(r['log']),1.,rtol=5.e-12)
    return val


def crossed(val,p,fold):
    """Weighted decomposition for independently assigned training fold and geometry."""
    n,k=val.shape
    if len(p)!=n or abs(p.sum()-1.)>1.e-11 or np.any(p<=0.):
        raise ValueError('weights')
    obs=val[np.arange(n),fold]
    q=np.bincount(fold,weights=p,minlength=k)
    if not np.all(q>0.):
        raise ValueError('fold')
    mu=p@obs
    center=p@val
    line=val@q
    mean=p@line
    fitted=np.bincount(fold,weights=p*obs,minlength=k)/q
    total=p@(obs-mu)**2
    between=q@(fitted-mu)**2
    residual=p@(obs-fitted[fold])**2
    np.testing.assert_allclose(total,between+residual,atol=5.e-14)
    ideal=p@((val-mean)**2@q)
    weight=q@(center-mean)**2
    position=p@(line-mean)**2
    interaction=p@((val-line[:,None]-center+mean)**2@q)
    np.testing.assert_allclose(ideal,position+weight+interaction,atol=5.e-14)
    neg=p@(val<0.)
    return dict(mean=mu,sd=np.sqrt(total),negative=p@(obs<0.),within_sd=np.sqrt(residual),
             between_sd=np.sqrt(between),cross_mean=mean,cross_sd=np.sqrt(ideal),
             weight_sd=np.sqrt(weight),position_sd=np.sqrt(position),
             interaction_sd=np.sqrt(interaction),mean_fixed_sd=np.sqrt(position+interaction),
             min_neg=neg.min(),max_neg=neg.max(),min_mean=center.min(),max_mean=center.max())


def diagnose(v,obs,rep,r,area,layer):
    sel=np.nonzero(v.test)[0]
    fold=v.fold()[sel]
    slope=v.d[v.test][:,1]
    p=1./(v.test.sum(axis=1)[sel]*len(v.ra))
    u=r['basis'][0]
    out=[]
    for limit,roll in [(4000,0.),(4000,.2),(11000,0.),(17000,0.)]:
        j=b.GRID.index((limit,roll))
        z=obs@rep[:,2*j]
        w=z[:,:f.K]@u[:,:,0].T
        t=z[:,:f.K]@u[:,:,1].T
        for tag,x in [('actual',slope[:,None]),('mean',p@slope)]:
            row=crossed(w+x*t,p,fold)
            if tag=='actual':
                np.testing.assert_allclose(row['mean'],r['measured'][0,j],atol=2.e-12)
            out.append(dict(area=area,layer=layer,limit=limit,roll=roll,d=tag,**row))
    return out


def analyze(v,area,layer,obs,rep):
    fold=v.fold()
    tab=np.column_stack([f.sufficient(v),z.compressed(v,obs)])
    q=f.rowsum(tab,fold,f.FOLDS)
    r=z.fit(q[None],rep)
    val=sensitivity(r)[0]
    stats=[]
    for width,phase in f.s.GRID:
        reg=f.s.s.region(v.ra,width,phase)
        ids,lost,h=z.jack(tab,q,fold,reg,rep)
        df=len(ids)-1
        y=sensitivity(h)
        half=y.std(axis=0)*np.sqrt(df)*f.t.isf(.00625,df)
        stats.append([half,y.min(axis=0),y.max(axis=0)])
    x=np.array(stats)
    out=[]
    for j,(L,roll) in enumerate(b.GRID):
        half=x[:,0,j].max()
        out.append(dict(area=area,layer=layer,limit=L,roll=roll,n=len(v.ra),value=val[j],
            low=val[j]-half,high=val[j]+half,min_delete=x[:,1,j].min(),max_delete=x[:,2,j].max(),
            response=r['measured'][0,j],ref=r['aperture'][0,j],
            ratio=r['ratio'][0,0],positive=int(val[j]>0.)))
    return out,diagnose(v,obs,rep,r,area,layer)


def run():
    data=a.collect()
    rep=b.representation()
    rows,cross=[],[]
    for area in f.AREAS:
        use,obs=z.geometry(data,area)
        for j,layer in enumerate(a.MAPS):
            v=f.panel(data,area,j)
            np.testing.assert_array_equal(v.test,use)
            tab,extra=analyze(v,area,layer,obs,rep)
            rows+=tab
            cross+=extra
    a.write('signed',rows)
    a.write('cross',cross)
    df=f.pd.DataFrame(cross)
    print(df[(df.layer=='triple')&(df.limit==4000)].round(6).to_string(index=False))


if __name__=='__main__':
    run()
