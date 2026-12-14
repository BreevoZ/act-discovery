"""Z65. Compensated ACT stacks at radio components and fixed spherical offsets."""
import numpy as np
import pandas as pd
from . import radio_direct_data as b

c,rs,d=b.cl,b.rs,b.d
FAMILY=[('nvss_faint',None),('nvss_bright',None),('sumss_bright',None),
        ('nvss_faint','nvss_bright')]
BANDS=['low','5_10','10_20','20_50','50_100','100_200','200_500','500_1000','1000_plus']


def selection(data,j=0,minimum=2):
    valid=b.clear(data['channel'],j)
    use=valid[:,0]&(valid[:,1:].sum(axis=1)>=minimum)
    return use,valid[:,1:]


def matched(field,valid):
    n=valid.sum(axis=1)
    if np.any(n<=0.):
        raise ValueError('no usable offset')
    x=field[:,0].astype(float)
    y=np.einsum('nk,nkmr->nmr',valid/n[:,None],field[:,1:])
    return np.stack([x,y,x-y],axis=1)


def bands(flux):
    for tag,lo,hi in zip(BANDS,b.BANDS[:-1],b.BANDS[1:],strict=True):
        yield tag,(flux>=lo)&(flux<hi)


def profile(area,key,cell,value,flux,neighbor,cluster,detail=True):
    cells,n,x=rs.counts(cell,value)
    mu,se,loo=rs.summarize(n,x)
    row=dict(area=area,band=key,n=len(value),blocks=len(cells),largest=n.max()/n.sum(),
          median_flux=np.median(flux),crowded=(neighbor<=3.).mean(),cluster=(cluster<=10.).mean())
    rows=[]
    for i,name in enumerate(d.MAPS):
        for j,r in enumerate(d.RADII):
            if not detail and j!=d.MAIN:
                continue
            a,b,f=mu[:,i,j]
            wa,wb,wf=se[:,i,j]
            rows.append(dict(**row,map=name,radius=r,on=a,on_se=wa,ref=b,ref_se=wb,
                 value=f,se=wf,lo_delete=loo[:,2,i,j].min(),hi_delete=loo[:,2,i,j].max(),
                 median=np.median(value[:,2,i,j])))
    return rows,(cells,n,x[:,2,1,d.MAIN])


def extra(area,key,data,cell,valid,mask,case,variant='main'):
    """One flux class at a time. Keep the same valid offset set for all maps."""
    i=mask&case
    values=matched(data['field'][i],valid[i])
    if variant in ['winsor','trim']:
        t=values[:,2,1,d.MAIN]
        if variant=='trim':
            lower,upper=np.percentile(t,[.5,99.5])
            subset=(t>=lower)&(t<=upper)
            i=np.flatnonzero(i)[subset]
            values=values[subset]
        else:
            # Use a fixed cap on individual paired T differences, diagnostic only.
            values[:,2,1,:]=np.clip(values[:,2,1,:],-20.,20.)
    if len(values)<50 or len(np.unique(cell[i]))<5:
        return []
    rows=profile(area,key,cell[i],values,data['flux'][i],data['neighbor'][i],data['cluster'][i],False)[0]
    if variant=='winsor':
        rows=[q for q in rows if q['map']=='tsznull']
    for q in rows:
        q['case']=variant
        if variant=='winsor':
            q.update(on=np.nan,ref=np.nan,on_se=np.nan,ref_se=np.nan)
    return rows


def sensitivity(data,area,cell):
    out=[]
    keep,valid=selection(data)
    flux=data['flux']
    cases={'all4':valid.all(axis=1),'isolated':data['neighbor']>3.,'isolated6':data['neighbor']>6.,
           'no_ACT':data['cluster']>10.,'compact':data['compact']>0.,'extended':data['compact']==0.,
           'below200':flux<200.,'below500':flux<500.,
           'stable':(data['cluster']>10.)&(data['neighbor']>3.)&(flux<500.),
           'edge':~b.clear(data['channel'][:,0],1),'bright_edge':~b.clear(data['channel'][:,0],2),
           'north_gal':None,'south_gal':None}
    lat=b.o.SkyCoord(data['ra'],data['dec'],unit='deg').galactic.b.deg
    cases['north_gal']=lat>0.
    cases['south_gal']=lat<0.
    for label,mask in [('bright',flux>=50.),('low',flux<5.),('under20',flux<20.)]:
        if np.count_nonzero(mask)<50:
            continue
        for tag,extra_mask in cases.items():
            out.extend(extra(area,label,data,cell,valid,keep&mask,extra_mask,tag))
        for tag in ['trim','winsor']:
            out.extend(extra(area,label,data,cell,valid,keep,mask,tag))
        for j in [1,2]:
            strict,allow=selection(data,j)
            out.extend(extra(area,label,data,cell,allow,strict,mask,'radius'+str(int(b.RANGES[j]))))
            out.extend(extra(area,label,data,cell,valid,keep&mask,b.clear(data['channel'][:,0],j),
                             'center'+str(int(b.RANGES[j]))))
    return out


def run():
    out={k:[] for k in ['profile','check','block','coarse']}
    test={}
    for area in b.b.AREAS:
        data=b.collect(area)
        cell=rs.sky_blocks(data['ra'],data['dec'])
        keep,valid=selection(data)
        flux=data['flux']
        measure=matched(data['field'][keep],valid[keep])
        for tag,mask in [('all',flux>0.),('bright',flux>=50.),('under20',flux<20.),*bands(flux)]:
            i=keep&mask
            if not i.any():
                continue
            if np.unique(cell[i]).size<3:
                raise ValueError('sparse flux group')
            result,blocks=profile(area,tag,cell[i],measure[mask[keep]],flux[i],
                                  data['neighbor'][i],data['cluster'][i])
            out['profile'].extend(result)
            if tag=='bright' or (area=='north' and tag=='low'):
                name=hname(area,tag)
                test[name]=blocks
                out['block'].extend(dict(sample=name,cell=k,n=n,total=t)
                        for k,n,t in zip(*blocks,strict=True))
        del measure
        out['check'].extend(sensitivity(data,area,cell))
        del data
    out['test']=c.inference(test,pairs=FAMILY)
    for scale in c.COARSE:
        out['coarse'].extend(c.inference(test,scale,FAMILY))
    print(pd.DataFrame(out['test']).to_string(index=False),flush=True)
    for name,rows in out.items():
        b.write(name,rows)


def hname(area,tag):
    return b.h.RADIO[area]+'_'+('faint' if tag=='low' else tag)


if __name__=='__main__':
    run()
