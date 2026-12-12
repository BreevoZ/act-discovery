"""Where does the excess change? Profiles conditioned on observed sky and aperture scales."""
import numpy as np
import pandas as pd
from .redistribution import Sky,volume,center,change,curved,inputs,OUT,analyze,result,diff,RINGS,ARCMIN,dip
from .pivotal import intercepts
from .projected import log_contrast
from .exclusion import arcmin_mpc


def stacks(d,coord,bounds):
    n=len(d.a)
    b=np.searchsorted(bounds,coord,side='right')-1
    j=len(bounds)-1
    take=(b>=0)&(b<j)
    idx=d.i[take]*j+b[take]
    h=np.bincount(idx,weights=d.w[take],minlength=n*j)
    return h.reshape(n,j)/volume(bounds[:-1],bounds[1:])


def test_profile(p,label,screen,fields,edges,trend=None):
    names=list(fields)
    keep=p.k&screen
    data=np.stack(list(fields.values()),axis=2)
    n,m,t=data.shape
    # Work one ring at a time for a small geographic covariance.
    out=[]
    for j in range(m):
        z=analyze(p.a,data[:,j],keep)
        item=dict(group=label,n=z['n'],lo=edges[j],hi=edges[j+1],
                  x=center(edges[j],edges[j+1]),blocks=z['blocks'])
        for r,name in enumerate(names):
            item[name]=z['avg'][r]
            item[name+'_se']=np.sqrt(z['cov'][r,r])
        diag=np.eye(t)
        c=diag[0]-diag[1]
        item.update(log_contrast(z,c,'ratio'))
        item.update(log_contrast(z,c-diag[2]+diag[3],'relative'))
        if trend is not None:
            x=result(z,c-diag[4]+diag[5])
            item['left']=x['estimate']
            item['left_se']=x['se']
        out.append(item)
    return pd.DataFrame(out)


def curves(sky):
    a=sky.a
    sets=[('base',np.ones(len(a),bool)),('low_z',a.z.values<=.7),('high_z',a.z.values>.7),
          ('small',sky.angle*sky.ratio<1.15),('large',sky.angle*sky.ratio>=1.15),
          ('low_a',sky.ratio<.62),('mid_a',(sky.ratio>=.62)&(sky.ratio<.75)),('high_a',sky.ratio>=.75),
          ('spec',a.spec.values==1),('photo',a.spec.values==0),
          ('published',sky.ratio<=.8)]
    v=sky.pairs('separated')
    h={}
    for name,key,scheme in [('data','separated','data'),('random','separated','random'),
                            ('far','remote','data'),('far_ran','remote','random')]:
        h[name]=sky.pairs(key,scheme)
    out=[]
    for axis,edges in [('scaled',np.round(np.arange(1.15,2.551,.05),6)),
                       ('first',np.round(np.arange(.60,1.601,.025),6)),
                       ('angle',np.round(np.arange(1.,4.001,.10),6))]:
        tables={}
        for name,d in h.items():
            x={'scaled':d.x,'first':d.q,'angle':d.q*sky.angle[d.i]}[axis]
            tables[name]=stacks(d,x,edges)
        if axis=='scaled':
            shift=change(sky.ratio,np.column_stack([edges[:-1],edges[1:]]))
            for key in ['data','random']:
                tables['model_'+key]=shift*diff(h[key].step())[:,None]
        for label,ok in sets:
            df=test_profile(v,label,ok,tables,edges,axis if axis=='scaled' else None)
            df['axis']=axis
            out.append(df)
        print(axis,len(out),flush=True)
        del tables
    return pd.concat(out,ignore_index=True)


def step_bins(sky):
    rows=[]
    r=np.round(np.arange(.4,.901,.025),5)
    a=sky.a
    for key in ['separated','wide','tight','primary','remote']:
        d=sky.pairs(key)
        q=d.step()
        z=sky.pairs(key,'random').step()
        y=np.column_stack([q,z,sky.ratio,sky.angle,a.z.values])
        for tag,mask in [('base',np.ones(len(a),bool)),('low_z',a.z.values<=.7),('high_z',a.z.values>.7)]:
            for l,u in zip(r[:-1],r[1:]):
                use=d.k&mask&(sky.ratio>=l)&(sky.ratio<u)
                if use.sum()<100:
                    continue
                v=analyze(a,y,use)
                n=v['n']
                avg=v['avg']
                i=result(v,[1.,-1.,0.,0.,0.,0.,0.])
                j=result(v,[1.,-1.,-1.,1.,0.,0.,0.])
                rows.append(dict(window=key,group=tag,lo=l,hi=u,n=n,frac=n/d.k.sum(),a=avg[4],
                                 angle=avg[5],z=avg[6],inside=avg[0],outside=avg[1],ri=avg[2],ro=avg[3],
                                 step=i['estimate'],step_se=i['se'],net=j['estimate'],net_se=j['se'],
                                 weighted=i['estimate']*n/d.k.sum(),weighted_se=i['se']*n/d.k.sum()))
    return pd.DataFrame(rows)


def sharp(sky):
    """Look specifically for an additional sharp feature near the catalog pair exclusion scale."""
    rows=[]
    a=sky.a
    for key in ['separated','wide','tight','primary','remote']:
        for scheme in ['data','random','net']:
            d=sky.pairs(key,scheme)
            for h in [.1,.15,.2]:
                q=intercepts(len(a),d.i,d.x,d.w,h=h,edge=1.50)
                for tag,m in [('base',d.k),('large',d.k&(sky.angle*sky.ratio>=1.15)),
                              ('low_z',d.k&(a.z.values<=.7)),('high_z',d.k&(a.z.values>.7))]:
                    stats=analyze(a,q,m)
                    item=result(stats,[1.,-1.])
                    rows.append(dict(window=key,scheme=scheme,group=tag,h=h,n=stats['n'],
                                     inside=stats['avg'][0],outside=stats['avg'][1],**item))
    return pd.DataFrame(rows)


if __name__=='__main__':
    sky=Sky(*inputs())
    for name,func in [('curves',curves),('bins',step_bins),('sharp',sharp)]:
        t=func(sky)
        t.to_csv(OUT/f'redistribution_{name}.csv',index=False,float_format='%.12g')
        print(name,len(t),flush=True)
