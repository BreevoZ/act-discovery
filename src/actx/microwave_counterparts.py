"""Z50c. Empirical radio and microwave interactions, design information and controls."""
import numpy as np
import pandas as pd
from . import microwave_interaction as g

q,h,s,m=g.q,g.h,g.s,g.m
PRIMARY={'core_AB':0,'radial':1}
DIAGNOSTICS=['core_AB','radial','transverse','edge_AB','radial_x','radial_y']


def test(out,t,ok,z,counts,tag,case,method,width=6.,offset=0.,radius=40,ctrl=10):
    valid=ok[:,0]
    blank=g.labels(counts,'correct' if method=='diagonal' else method)
    if method=='pooled':
        # Estimate the common coverage in this survey only.
        blank=(counts[:,0]==0)/(counts[valid,1:]==0).mean()
    sky=s.rs.sky_blocks(t.ra.values,t.dec.values,width,offset)
    groups=h.groupings(s.class_labels(t),z)
    base=dict(tag=tag,case=case,method=method,width=width,offset=offset,radius=radius,control=ctrl)
    for name in DIAGNOSTICS:
        plan=(case=='main' and method in ('raw','correct') and name in PRIMARY)
        use=ok[:,int(name=='edge_AB')]
        block=sky[use]
        matrix=[(k[use],v[use]) for k,v in groups[name]]
        b,w,u,v=g.totals(block,matrix,blank[use],method)
        design=g.design(w)
        key=dict(**base,test=name,fields=use.sum(),empty=(counts[use,0]==0).sum(),
                 background=(counts[use,1:]>0).mean(),weighted_empty=blank[use].sum(),
                 signed_rows=(blank[use]>1.).sum(),**design)
        out['interaction_design'].append(key)
        if not key['valid']:
            if plan:
                raise ArithmeticError('primary support')
            continue
        idx=PRIMARY[name] if plan else None
        rows=g.results(w,u,v,idx)
        for j,(label,row) in enumerate(zip(h.NAMES,rows,strict=True)):
            entry=dict(**key,map=label,**row)
            out['interaction'].append(entry)
            if j==idx:
                out['interaction_test'].append(entry.copy())
        if plan:
            for j,code in enumerate(b):
                line=dict(**base,test=name,block=code)
                for k in range(w.shape[1]):
                    line.update({'w'+str(k):w[j,k],'miss'+str(k):u[j,k,idx],'hit'+str(k):v[j,k,idx]})
                out['interaction_blocks'].append(line)


def other(t,tag,control):
    """Reconstruct 40 arcsec flags at the other original control positions."""
    r=q.r
    a=r.rp.targets(tag)
    z=r.project(a,r.rp.data(a,tag,control),radius=control)
    keep=(a['mask'].values=='S')&a.group.eq('single').values
    j=z['center']
    field=pd.Index(t.component).get_indexer(a.component)
    inside=keep[j]&(np.hypot(z['west'],z['north'])<=40.)
    dest=field[j[inside]]
    assert (dest>=0).all()
    result=np.zeros((len(t),9),int)
    np.add.at(result,(dest,z['slot'][inside]),1)
    return result


def run():
    t,data=m.collect()
    ok,z=h.prepare(data[0])
    dist=q.distance(t)['all'][:,0]
    out={k:[] for k in ['interaction','interaction_test','interaction_blocks','interaction_design']}
    for tag in q.r.rp.TAGS:
        sel,counts=q.radio(t,tag)
        k=ok&sel[:,None]
        d=counts['40']
        for method in ['raw','correct','pair','diagonal','even','odd','pooled','off']:
            test(out,t,k,z,d,tag,'main',method)
        for width,offset in [(3.,0.),(6.,3.),(12.,0.),(18.,9.)]:
            test(out,t,k,z,d,tag,'grid','correct',width,offset)
        for size in [25,60]:
            test(out,t,k,z,counts[str(size)],tag,'radius','correct',radius=size)
        test(out,t,k&(dist[:,None]>15.),z,d,tag,'far','correct')
        for ctrl in [7.,18.]:
            alt=other(t,tag,ctrl)
            np.testing.assert_array_equal(alt[:,0],d[:,0])
            test(out,t,k,z,alt,tag,'control','correct',ctrl=ctrl)
    if len(out['interaction_test'])!=8:
        raise ArithmeticError('primary interaction family')
    for row,v in zip(out['interaction_test'],s.rs.holm([e['p'] for e in out['interaction_test']])):
        row['holm']=v
    tab=pd.DataFrame(out['interaction'])
    ref=pd.read_csv(h.OUT/'microwave_composition.csv')
    for name in ['miss','hit']:
        a=tab[(tab.method=='raw')&tab.test.isin(['core_AB','edge_AB','radial','transverse'])]
        b=ref[ref.case=='main']
        j=a.merge(b,on=['map','tag','test'],validate='1:1')
        assert len(j)==len(a)==len(b)
        np.testing.assert_allclose(j[name],j[name+'_diff'],atol=1.e-9,rtol=0.)
    for key,x in out.items():
        h.write(key,x)
    print(pd.DataFrame(out['interaction_test'])[['tag','method','test','map','miss','hit','value',
             'se','lo95','hi95','p','holm']].to_string(index=False))


if __name__=='__main__':
    run()
