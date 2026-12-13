"""Z28b. Paired changes under energy normalization, sampling and catalog exclusion."""
import numpy as np
import pandas as pd
from . import moving_mask as k,moving_stats as s
from .compact import write_csv
from .inference import group_sum,holm

a,al=s.a,s.al
ALT=['main','shared','strict']
LINKS={'sub_fixed':'native','sub_new':'native','select5':'native','mask5':'select5',
       'select10':'native','mask10':'select10','clear':'native',**{name:'native' for name in ALT}}
BOTH=['native']+ALT
PRIMARY=['y4','cib4']


def versions(z,parent):
    for j,v in enumerate(k.CASES):
        yield v,{field:z[field][:,j] for field in ['matrix','n','power','summed','support']}
    for j in range(1,len(k.r.MODELS)):
        yield k.r.MODELS[j],k.from_parent(parent,j)


def support(tag,z,parent):
    old,new=z['changed'].sum(axis=0)
    for key,t in versions(z,parent):
        n=t['n'].sum()
        g=(t['n']>0).sum()
        rms=np.sqrt(t['power'].sum(axis=0)/n)
        usable=t['summed'][:,k.FIELDS.index('usable')].sum(axis=0)/(5.*n)
        matched=t['summed'][:,k.FIELDS.index('matched')].sum(axis=0)/n
        for i,radius in enumerate(al.RADII):
            yield dict(survey=tag,selection=key,radius=radius,eligible=t['support'].sum(),
                 n=n,groups=g,rms=rms[i],usable=usable[i],matched=matched[i],
                 lost=old,gained=new,audits=int(z['audit'][:,0].sum()),
                 sub_error=z['audit'][:,1].max(),disk_error=z['audit'][:,2].max())


def response(raw,rms):
    """Point, centered ratio contributions and actual deletions. Keep empty areas."""
    y=raw['matrix']
    n=raw['n']
    size=n.sum()
    t=n.reshape((-1,1,1,1,1))
    if (n<0.).any() or size<=n.max() or (abs(y[n==0])>0.).any():
        raise ValueError('support')
    point=y.sum(axis=0)/size
    dev=(y-t*point)/size
    leave=(y.sum(axis=0)-y)/(size-t)
    if rms:
        p=raw['power'][:,None,None,:,None]
        energy=p.sum(axis=0)
        if (energy<=p.max(axis=0)).any():
            raise ArithmeticError('one area residual')
        factor=np.sqrt(size/energy)
        dev=(dev-.5*point*(p/energy-t/size))*factor
        point=point*factor
        leave=leave*np.sqrt((size-t)/(energy-p))
    np.testing.assert_allclose(dev.sum(axis=0),0.,atol=3.e-11)
    return dict(n=n,point=point,u=dev,leave=leave)


def interact(one,two=None):
    if two is None:
        keep=one['n']>0
        return keep,one['point'],one['u'][keep],one['leave'][keep]
    keep=(one['n']+two['n'])>0
    return (keep,one['point']-two['point'],(one['u']-two['u'])[keep],
            (one['leave']-two['leave'])[keep])


def options(key,out):
    yield key,'none',interact(out[key])
    if key in LINKS:
        old=LINKS[key]
        yield key,old,interact(out[key],out[old])
    if key in ['mask5','mask10']:
        yield key,'native',interact(out[key],out['native'])


def test(tag,z,parent,rms):
    vals={key:response(x,rms) for key,x in versions(z,parent) if not rms or key in BOTH}
    for key in vals:
        for name,comparison,components in options(key,vals):
            selected,estimate,delta,leave=components
            ids=z['block'][selected]
            meta=dict(survey=tag,scale='rms' if rms else 'raw',selection=name,
                      comparison=comparison,n=vals[key]['n'].sum())
            for width,offset in a.GEO:
                geo=a.merge_blocks(ids,width,offset)
                u=group_sum(delta,geo)
                item=dict(**meta,groups=len(u),width=width,offset=offset)
                for i,filt in enumerate(al.FILTERS):
                    for j,field in enumerate(k.FIELDS):
                        if width>6 and field not in PRIMARY+['matched']:
                            continue
                        info=dict(**item,filter=filt,field=field)
                        mat=estimate[i,j]
                        vec=u[:,i,j]
                        deleted=leave[:,i,j]
                        row=s.measure(mat,vec,deleted,'trace')
                        yield dict(**info,test='trace',**row)
                        if comparison=='none' and field in PRIMARY+['matched']:
                            yield dict(**info,test='all',**s.full(mat,vec,deleted,False))


def adjust(t):
    sel=t.scale.eq('raw')&t.selection.isin(['mask5','mask10'])&t.field.isin(PRIMARY)&t.test.eq('trace')
    for name,prob,pick in [('outside','one',t.comparison.eq('none')),
            ('removal','two',t.comparison.isin(['select5','select10']))]:
        use=sel&pick
        groups=t[use].groupby(['filter','width','offset'])
        if (groups.size()!=8).any() or len(groups)!=2*len(a.GEO):
            raise ValueError('mask family')
        t.loc[use,'family']=name
        t.loc[use,'adjusted']=groups[prob].transform(holm)


def run():
    info,tests=[],[]
    for tag in k.r.cx.TAGS:
        z,parent=k.collect(tag,read_only=True)
        info.extend(support(tag,z,parent))
        for rms in [False,True]:
            tests.extend(test(tag,z,parent,rms))
    t=pd.DataFrame(tests)
    adjust(t)
    q=t.scale.eq('raw')&t.comparison.eq('none')&(t.width==6)&t.field.eq('y4')
    print(t[q&t.test.eq('trace')&t['filter'].eq('edge')][
                ['survey','selection','n','value','se','one','adjusted']].to_string(index=False))
    write_csv(k.c.OUT/'moving_mask_support.csv',pd.DataFrame(info))
    write_csv(k.c.OUT/'moving_mask_fits.csv',t)


if __name__=='__main__':
    run()
