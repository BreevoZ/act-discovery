"""Z29. Conditional dispersion, variance allocation and attribution of the edge."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import radius_parts as p,moving_stats as s
from .ratios import fieller
from .compact import write_csv
from .inference import group_sum,holm

al,a=s.al,s.a
PARTS=['P','L8','L12','L16','W','full','P_minus_W']
SPLIT=np.vstack([np.eye(4),np.array([[0.,1.,1.,1.],[1.,1.,1.,1.],[1.,-1.,-1.,-1.]])])
Y=s.Y
CONTROL=['other','T','usable']
MAIN=Y+CONTROL+['matched','spectra']
FILES=['optical','matrix','contrasts','shares']


def means(n,values):
    size=n.reshape((len(n),)+(1,)*(values.ndim-1))
    avg=values.sum(axis=0)/n.sum()
    u=(values-size*avg)/n.sum()
    leave=(values.sum(axis=0)-values)/(n.sum()-size)
    return avg,u,leave


def optics(tag,z):
    idx=z['n']>0
    n=z['n'][idx]
    count=z['count'][idx].sum(axis=0)
    for i,model in enumerate(p.MODELS):
        gram=z['gram'][idx,i]
        p2=gram[:,:,0,0]
        w2=gram[:,:,1:,1:].sum(axis=(2,3))
        pw=gram[:,:,0,1:].sum(axis=2)
        total=gram.sum(axis=(2,3))
        data=dict(p2=p2,w2=w2,pw=pw,total=total,coarse_product=p2+pw,within_product=w2+pw)
        for j in [1,2,3]:
            data[f'L{int(al.RADII[j-1])}_2']=gram[:,:,j,j]
        if model=='raw':
            ref=z['predicted'][idx].sum(axis=2)
            data.update(coarse=z['sums'][idx,:,0],within=z['sums'][idx,:,1:].sum(axis=2),
                        predicted=ref,gap=w2-ref,
                        off_diagonal=w2-np.trace(gram[:,:,1:,1:],axis1=2,axis2=3))
        for name,raw in data.items():
            val,dev,leave=means(n,raw)
            for k,r in enumerate(al.RADII):
                yield dict(survey=tag,model=model,radius=r,quantity=name,n=n.sum(),groups=len(n),
                    count=count[k,0],empty=count[k,1],single=count[k,2],multiple=count[k,3],
                    value=val[k],se=s.grouped(dev[:,k]),low=leave[:,k].min(),high=leave[:,k].max(),
                    direct=z['audit'][:,0].sum(),largest=z['audit'][:,1:].max())


def split(raw):
    """Linear identities in each region, retained for paired errors."""
    out=np.einsum('gphfik,lp->glhfik',raw,SPLIT)
    np.testing.assert_allclose(out[:,4]+out[:,0],out[:,5],atol=2.e-10)
    np.testing.assert_allclose(out[:,4]+out[:,6],out[:,0],atol=2.e-10)
    return out


def share(point,dev):
    # Recover P / full. A non-bounded Fieller set can include arbitrarily large ratios.
    x,y=point[0],point[5]
    v=dev[:,[0,5]]
    cov=v.T@v*len(dev)/(len(dev)-1.)
    shape,low,high=fieller(x,y,cov,len(dev))
    return dict(numerator=x,denominator=y,ratio=x/y if y!=0. else np.nan,
                set95=shape,left=low,right=high)


def coefficients(meta,block,n,matrices):
    val,dev,leave=means(n,matrices)
    g=len(n)
    se=s.grouped(dev)
    for part in p.l.TERMS:
        j=PARTS.index(part)
        for i,k in np.ndindex((3,3)):
            yield 'matrix',dict(**meta,n=n.sum(),groups=g,part=part,
                  optical=al.RADII[i],measured=al.RADII[k],value=val[j,i,k],se=se[j,i,k])
    for name,w in al.WEIGHTS.items():
        targets=PARTS if name in ['pair12_16','trace'] else ['P','W','full']
        mult=(name=='pair12_16' and meta['field'] in MAIN and meta['model']=='joint')
        pt=np.einsum('kij,ij->k',val,w)
        influence=np.einsum('gkij,ij->gk',dev,w)
        deltas=np.einsum('gkij,ij->gk',leave,w)
        for width,offset in a.GEO if mult else a.GEO[:1]:
            groups=a.merge_blocks(block,width,offset)
            z=group_sum(influence,groups)
            err=s.grouped(z)
            high=deltas.max(axis=0)
            low=deltas.min(axis=0)
            stats=pt/np.where(err>1.e-14,err,np.nan)
            entry=dict(**meta,n=n.sum(),groups=len(z),contrast=name,width=width,offset=offset)
            if mult and meta['field'] in Y+['matched','spectra']:
                yield 'shares',dict(**entry,**share(pt,z))
            for part in targets:
                j=PARTS.index(part)
                defined=np.isfinite(stats[j])
                yield 'contrasts',dict(**entry,part=part,value=pt[j],se=err[j] if defined else np.nan,
                    one=student.sf(stats[j],len(z)-1) if defined else np.nan,
                    two=2.*student.sf(abs(stats[j]),len(z)-1) if defined else np.nan,
                    low=low[j],high=high[j],peak=abs(z[:,j]).max()/err[j] if defined else np.nan)


def adjust(frame):
    active=frame.model.eq('joint')&frame.contrast.eq('pair12_16')
    pred=frame.part.isin(['P','P_minus_W'])
    for name,use,size,which,by in [
        ('primary',pred&frame.field.isin(Y),8,'one',['filter']),
        ('within',frame.part.eq('W')&frame.field.isin(Y),8,'two',[]),
        ('controls',frame.part.isin(['P','W'])&frame.field.isin(CONTROL),12,'two',['filter'])]:
        ok=active&use
        groups=frame[ok].groupby(['width','offset']+by)
        if len(groups)!=len(a.GEO)*(2 if by else 1) or (groups.size()!=size).any():
            raise ValueError('incomplete comparison set')
        if frame.loc[ok,which].isna().any():
            raise ValueError('undefined primary comparison')
        frame.loc[ok,'family']=name
        frame.loc[ok,'adjusted']=groups[which].transform(holm)


def run():
    tables={f:[] for f in FILES}
    for tag in p.r.cx.TAGS:
        z=p.collect(tag,read_only=True)
        tables['optical'].extend(optics(tag,z))
        take=z['n']>0
        block,n=z['block'][take],z['n'][take]
        data=z['response'][take]
        for model,raw in [('joint',data[:,1]),('marginal',data[:,2]),('shared',data[:,3]),
                          ('shared_change',data[:,3]-data[:,1])]:
            components=split(raw)
            for i,label in enumerate(al.FILTERS):
                for j,field in enumerate(p.FIELDS):
                    cfg=dict(survey=tag,model=model,filter=label,field=field)
                    for key,row in coefficients(cfg,block,n,components[:,:,i,j]):
                        tables[key].append(row)
    out={k:pd.DataFrame(v) for k,v in tables.items()}
    z=out['contrasts']
    adjust(z)
    take=z.model.eq('joint')&z.contrast.eq('pair12_16')&z.field.eq('y4')&(z.width==6)
    print(z[take][['survey','filter','part','value','se','adjusted']].to_string(index=False))
    for key,t in out.items():
        write_csv(p.c.OUT/f'radius_layer_{key}.csv',t)


if __name__=='__main__':
    run()
