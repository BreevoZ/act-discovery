"""Z53b. Direct recomputation of count-oriented contrast and finite-window tests."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import microwave_finite as f

rs=f.rs
MAPS=f.m.MAPS
T=MAPS.index('tsznull')
GROUP=['miss','hit','interaction']
CUTS={'ra10':('x',10.,20.,1),'seam':('x',180.,20.,-1),'dec':('y',-5.,8.,-1)}


def records():
    rows=[]
    for tag in f.a.q.r.rp.TAGS:
        t,flag,d=f.read(tag)
        eligible=(t.x.values%3!=1)&(t.y.values%3!=1)
        ra,dec=d['position'].T
        z=d['gradient']
        raw=dict(tag=tag,component=t.component,x=t.x,y=t.y,hit=flag.astype(int),
                 cell=rs.sky_blocks(t.ra.values,t.dec.values),ra=ra%360.,dec=dec)
        for k,key in enumerate(['x','y']):
            raw['s'+key]=np.sign(1-raw[key].values%3).astype(int)
            for j,name in enumerate(MAPS):
                raw[key+'_'+name]=z[:,0,j,k]
        rows.append(pd.DataFrame(raw)[eligible])
    t=pd.concat(rows,ignore_index=True)
    if t.component.duplicated().any() or np.any(t.sx*t.sy==0):
        raise ValueError('B sample')
    return t


def validate(t):
    """Direct matched means for each sign and sky region. No four-index tensors."""
    old=pd.read_csv(f.a.h.OUT/'microwave_orientation_test.csv')
    out=[]
    for tag,u in t.groupby('tag'):
        data=[]
        for key in ['x','y']:
            z=u.groupby(['cell','hit','s'+key])[key+'_tsznull'].agg(['mean','size'])
            cells=z.index.get_level_values('cell').unique().values
            y=cells//1000*6.-87.
            nx=np.rint(np.cos(np.deg2rad(y))*60)
            x=(cells%1000+.5)*360./nx
            flip=((x>=10.)&(x<180.)) if key=='x' else y< -5.
            load=z.unstack([1,2]).reindex(cells)
            val=[]
            for group in GROUP:
                ids={'hit':[1],'miss':[0],'interaction':[0,1]}[group]
                inv=np.zeros(len(cells))
                total=np.zeros(len(cells))
                for i,h in enumerate(ids):
                    for sign in [1,-1]:
                        inv+=1./load['size',h,sign].values
                        total+=(-1.)**i*load['mean',h,sign].values
                sel=np.isfinite(total)
                orient=np.where(flip,-1.,1.)
                val.append(np.average(total[sel]*orient[sel],weights=1./inv[sel]))
            data.append(val)
        for group,estimate in zip(GROUP,np.mean(data,axis=0)):
            r=old[(old.tag==tag)&(old.group==group)].iloc[0]
            np.testing.assert_allclose(estimate,r.value,atol=2.e-7,rtol=0.)
            out.append(dict(tag=tag,group=group,finite=estimate,primary=r.value,
                       difference=estimate-r.value))
    return out


def windows(v,weights,idcode):
    """Group means and delete-one curves for linear combinations of means."""
    code,j=np.unique(idcode,return_inverse=True)
    x=np.zeros((len(code),weights.shape[1],v.shape[1]))
    n=np.zeros(x.shape[:2])
    np.add.at(n,j,weights)
    np.add.at(x,j,weights[:,:,None]*v[:,None])
    den=np.concatenate([n.sum(axis=0,keepdims=True),n.sum(axis=0)-n])
    if (den<=0.).any() or len(code)<4:
        return None
    y=np.concatenate([x.sum(axis=0,keepdims=True),x.sum(axis=0)-x])
    return code,n,y/den[:,:,None]


def window(t,name,group,multiple=1.,cluster=6.,survey='pooled',rotate=False):
    key,cut,rad,orient=CUTS[name]
    dist=(t.ra.values-cut+180.)%360.-180. if key=='x' else t.dec.values-cut
    sel=abs(dist)<rad*multiple
    if survey!='pooled':
        sel&=t.tag.values==survey
    if group!='interaction':
        sel&=t.hit.values==int(group=='hit')
    if not sel.any():
        return
    u=t[sel]
    code=rs.sky_blocks(u.ra.values,u.dec.values,cluster)
    high=(dist[sel]*orient>=0.).astype(int)
    sign=(u['s'+key].values>0).astype(int)
    ids=2*high+sign
    if group=='interaction':
        ids+=u.hit.values*4
    proj={'x':'y','y':'x'}[key] if rotate else key
    vals=u[[proj+'_'+k for k in MAPS]].values
    levels=8 if group=='interaction' else 4
    res=windows(vals,np.eye(levels)[ids],code)
    if res is None:
        return
    blocks,n,q=res
    if levels==8:
        q=q[:,:4]-q[:,4:]
    lower=q[:,:2].mean(axis=1)
    upper=q[:,2:].mean(axis=1)
    est=upper-lower
    loo=est[1:]
    se=loo.std(axis=0)*np.sqrt(len(blocks)-1.)
    info=dict(cut=name,group=group,radius=rad*multiple,cluster=cluster,survey=survey,
             rotated=int(rotate),regions=len(blocks),fields=len(u),
             least=n.sum(axis=0).min(),least_regions=(n>0).sum(axis=0).min())
    pseudo=est[0]+(len(blocks)-1.)*(loo.mean(axis=0)-loo)
    return info,lower[0],upper[0],est[0],se,pseudo,blocks


def run():
    t=records()
    checked=validate(t)
    out=[]
    test=[]
    scores=[]
    for key in CUTS:
        for group in GROUP:
            for cfg in [{},dict(multiple=.5),dict(multiple=1.5),dict(cluster=12.),
                        dict(cluster=18.),dict(survey='nvss'),dict(survey='sumss'),dict(rotate=True)]:
                z=window(t,key,group,**cfg)
                if z is None:
                    if not cfg:
                        raise ArithmeticError((key,group,'primary support'))
                    continue
                info,lo,hi,v,se,pseudo,blocks=z
                for j,k in enumerate(MAPS):
                    row=dict(**info,map=k,side0=lo[j],side2=hi[j],difference=v[j],se=se[j],
                             p_student=2.*student.sf(abs(v[j]/se[j]),len(blocks)-1))
                    out.append(row)
                    if j==T and not cfg:
                        p=rs.sign(pseudo[:,j,None]/np.linalg.norm(pseudo[:,j]),n=f.a.s.SIGNS)
                        test.append(dict(**row,p=p[0],signs=f.a.s.SIGNS))
                        for code,r in zip(blocks,pseudo[:,j]):
                            scores.append(dict(cut=key,group=group,block=code,pseudo=r))
    if len(test)!=9:
        raise ArithmeticError('family')
    for row,p in zip(test,rs.holm([r['p'] for r in test])):
        row['holm']=p
    for name,rows in [('test',test),('window',out),('audit',checked),('scores',scores)]:
        f.a.h.write('boundary_'+name,rows)
    print(pd.DataFrame(test)[['cut','group','regions','fields','side0','side2','difference','se',
                               'p','holm']].to_string(index=False))


if __name__=='__main__':
    run()
