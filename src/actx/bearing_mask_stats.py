"""Z27e. Paired orientation sensitivities at fixed and reselected displacements."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import bearing_masks as b
from .compact import write_csv
from .inference import group_sum,holm

a,m=b.b.a,b.m


def weights(n=48):
    if n<8 or n%4:
        raise ValueError('full even grid')
    eye=np.eye(n)
    angles=np.arange(n)*2.*np.pi/n
    mean=np.ones(n)/n
    controls=dict(average=mean,east=eye[0],west=eye[n//2],east_average=eye[0]-mean,
       west_average=eye[n//2]-mean,averaged_axis=.5*(eye[0]+eye[n//2])-mean,
       near_quarter=.5*(eye[n//4]+eye[3*n//4])-mean,
       cos2=2.*np.cos(2.*angles)/n,sin2=2.*np.sin(2.*angles)/n,
       even_odd=2.*(-1.)**np.arange(n)/n)
    return controls


def estimates(z,j,k):
    den=z['power'][:,:,j,k]
    raw=z['num'][:,:,j,k]
    if (den<0.).any() or (raw[den==0]!=0.).any() or (den.sum(axis=0)<=0.).any():
        raise ArithmeticError('support')
    beta=raw.sum(axis=0)/den.sum(axis=0)[:,None]
    u=(raw-den[:,:,None]*beta)/den.sum(axis=0)[None,:,None]
    if np.any(den.max(axis=0)>=den.sum(axis=0)):
        raise ArithmeticError('one area only')
    leave=(raw.sum(axis=0)-raw)/(den.sum(axis=0)-den)[:,:,None]
    np.testing.assert_allclose(u.sum(axis=0),0.,atol=1.e-10)
    np.testing.assert_allclose(beta[:,0],beta[:,1:].sum(axis=1),atol=1.e-11)
    return den,beta,u,leave


def series(z,j,k):
    den,beta,u,leave=estimates(z,j,k)
    cfg=dict(mask=b.MASKS[j],term=b.cx.TERMS[k])
    block=z['block']
    total=z['size'][:,:,j].sum(axis=0)
    mean=z['counts'][:,:,j].sum(axis=0)/total[:,0,None]
    difference=beta-beta.mean(axis=0)
    avg=u.mean(axis=1)
    union=(den>0.).any(axis=1)
    for i,theta in enumerate(b.ANGLES):
        ok=den[:,i]>0.
        se=m.errors(u[ok,i],block[ok])
        paired=m.errors((u[:,i]-avg)[union],block[union])
        for f,name in enumerate(b.FIELDS):
            yield 'angles',dict(**cfg,angle=theta,field=name,groups=ok.sum(),n=total[i,0],pairs=total[i,1],
                exposure=den[:,i].sum(),mean=mean[i,f],value=beta[i,f],se=se[f],
                change=difference[i,f],change_se=paired[f],absolute_rank=1+(
                     abs(difference[:,f])>abs(difference[i,f])+1.e-15).sum(),
                signed_rank=1+(difference[:,f]<difference[i,f]-1.e-15).sum())
    for key,w in weights(len(beta)).items():
        v=w@beta
        selected=(den[:,abs(w)>1.e-14]>0.).any(axis=1)
        loo=np.einsum('gij,i->gj',leave[selected],w)
        signals=np.einsum('gij,i->gj',u[selected],w)
        geo=a.GEO if key in ['east_average','averaged_axis','average'] and k in (0,3) else m.GROUPS[:1]
        for width,offset in geo:
            group=a.merge_blocks(block[selected],width,offset)
            err=m.errors(signals,group)
            g=len(np.unique(group))
            if not np.isfinite(err).all():
                raise ArithmeticError('undefined uncertainty')
            for f,name in enumerate(b.FIELDS):
                yield 'stats',dict(**cfg,contrast=key,width=width,offset=offset,field=name,groups=g,
                   mean=(w@mean)[f],value=v[f],se=err[f],p=2.*student.sf(abs(v[f]/err[f]),g-1),
                   low=loo[:,f].min(),high=loo[:,f].max(),max_influence=(
                      abs(group_sum(signals[:,f],group)).max()/err[f]))


def verify(angles):
    ref=pd.read_csv(b.c.OUT/'cylinder_bearing.csv')
    sel=ref[(ref.model=='main')&ref['mask'].isin(b.MASKS)&ref.field.isin(b.FIELDS)&
            (ref.width==6)&ref.role.eq('measured')]
    result=angles[angles.angle==0.].merge(sel,on=['survey','term','mask','field'],validate='one_to_one')
    if len(result)!=48:
        raise ValueError('orientation test count')
    for key in ['n','pairs','exposure','mean','value','se']:
        np.testing.assert_allclose(result[key+'_x'],result[key+'_y'],atol=2.e-11,rtol=2.e-10)


def run():
    data=dict(angles=[],stats=[],audits=[])
    for tag in b.cx.TAGS:
        z,_=b.collect(tag)
        data['audits'].append(dict(survey=tag,areas=len(z['block']),mask=z['mask_test'].sum(),
                                  catalog=z['catalog_test'].sum()))
        for j in range(len(b.MASKS)):
            for k in range(4):
                for key,v in series(z,j,k):
                    data[key].append(dict(survey=tag,**v))
    out={k:pd.DataFrame(v) for k,v in data.items()}
    verify(out['angles'])
    frame=out['stats']
    pick=frame.term.eq('U')&frame.contrast.eq('east_average')
    groups=frame[pick].groupby(['field','width','offset'])
    if (groups.size()!=4).any() or len(groups)!=3*len(a.GEO):
        raise ValueError('test family')
    frame.loc[pick,'adjusted']=groups.p.transform(holm)
    print(frame[pick&(frame.width==6)][['survey','mask','field','value','se','p','adjusted']
        ].round(8).to_string(index=False))
    for key,t in out.items():
        write_csv(b.c.OUT/f'bearing_{key}.csv',t)


if __name__=='__main__':
    run()
