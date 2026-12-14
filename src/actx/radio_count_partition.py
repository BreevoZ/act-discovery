"""Z64b. Influence of rare counts and radial terms in the joint-veto departure."""
import numpy as np
from . import radio_count_targets as t,radio_rotation_data as rd
from . import catalog

r,rs,d,g=t.r,t.rs,t.d,t.g


def basis(count,y):
    """Terms to form localized expectations of a zero-mean score."""
    h=np.column_stack([np.ones(len(y)),count==0,count])
    return np.column_stack([h,h*y[:,None]])


def contribution(local,total):
    n,n0,s,f=total[...,:4].T
    if np.any(n0<=0.):
        raise ValueError('no zero-count positions')
    mean=f/n
    prob=n0/n
    rate=s/n
    x=local[...,3:]-mean[:,None,None]*local[...,:3]
    score=np.column_stack([-1.-rate,1./prob,np.ones(len(n))])
    return (x*score[:,None,:]).sum(axis=-1)/n[:,None]


def aggregate(b,row,labels):
    mask=np.column_stack(list(labels.values()))
    k,_,parts=rs.counts(b,mask[:,:,None]*row[:,None,:])
    n=len(k)
    total=parts.sum(axis=0)
    q=np.concatenate([total[None],total-parts])
    v=contribution(q,q[:,0])
    return v[0],np.sqrt(n-1.)*v[1:].std(axis=0),v[1:].min(axis=0),v[1:].max(axis=0)


def analyze(tab,count,y,sample,case):
    inside=tab.r.values<=2.1
    near=tab.dz.values<=.04
    labels={'all':count>=0,'core':inside,'outside':~inside,'agree':near,'other_z':~near,
           'zero':count==0,'one':count==1,'two':count==2,'three':count==3,'four_plus':count>=4,
           'three_plus':count>=3,'core_three_plus':inside&(count>=3)}
    row=basis(count,y)
    by=aggregate(tab.block.values,row,labels)
    direct=y[count==0].mean()-y.mean()+np.mean((count-count.mean())*y)
    v=by[0]
    np.testing.assert_allclose([v[0],v[1]+v[2],v[3]+v[4],v[5:10].sum()],direct,atol=1.e-11)
    centers=tab.center.values
    _,_,sums=rs.counts(centers,row)
    loo=sums.sum(axis=0)-sums
    leave=contribution(loo[:,None],loo)
    rows=[]
    for j,(name,i) in enumerate(labels.items()):
        rows.append(dict(sample=sample,case=case,part=name,anchors=i.sum(),
                         centers=len(np.unique(centers[i])),value=v[j],se=by[1][j],
                         lo_delete=by[2][j],hi_delete=by[3][j]))
    return rows,dict(sample=sample,case=case,anchors=len(y),blocks=tab.block.nunique(),
            centers=len(sums),value=direct,se=by[1][0],lo_center=leave.min(),hi_center=leave.max())


def run():
    q,s,field,hits=g.inputs()
    tab=rd.anchors(q,s)
    data=rd.collect(tab)
    selected=tab.catalog.values=='ACT'
    sub=tab[selected].reset_index(drop=True)
    i=sub.anchor.values
    np.testing.assert_equal(i,np.flatnonzero(s['cluster_mas']<=600000))
    y=field[i,0,1,0]-field[i,0,1,1]
    n=t.a.h.regions(hits['number'][i],1)[:,2]
    valid=data['valid'][selected].sum(axis=1)
    rotation=data['field'][selected,:,0,1].sum(axis=1,dtype=float)/np.maximum(valid,1)
    with catalog.table('act') as z:
        score=z['fixed_SNR'].astype(float)[sub.center.values]
        clean=z['flags'][sub.center.values]==0
    out=[]
    total=[]
    cases={'all':n>=0,'east':~sub.west.values,'west':sub.west.values,
            'clean':clean,'snr12':score<=12.,'snr8':score<=8.,
            'at_most_3':n<=3,'at_most_2':n<=2,
            'main':valid>=8,'east_rot':(valid>=8)&~sub.west.values,
            'west_rot':(valid>=8)&sub.west.values,'complete':valid==16}
    for name,k in cases.items():
        fields={'O':y}
        if name in ['main','east_rot','west_rot','complete']:
            fields.update(B=rotation,residual=y-rotation)
        if name=='all':
            for cap in [5.,10.,20.]:
                fields['clip'+str(int(cap))]=np.clip(y,-cap,cap)
        for label,f in fields.items():
            info,main=analyze(sub[k],n[k],f[k],name,label)
            out.extend(info)
            total.append(main)
            if name in ['main','all']:
                print(main,flush=True)
    r.write('partition',out)
    r.write('sensitivity',total)


if __name__=='__main__':
    run()
