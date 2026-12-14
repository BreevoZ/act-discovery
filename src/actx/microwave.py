"""Z50. Fixed tests on DR6.02 y and temperature, map differences and controls."""
import numpy as np
import pandas as pd
from . import microwave_extract as m,microwave_stats as s
from .compact import write_csv
from .fetch import ROOT

NAMES=m.MAPS+['cib4_minus_y4','triple_minus_y4']
PRIMARY=['core_AB','edge_AB','edge_mean','radial']
EXTRA=['core_mean','transverse','radial_x','radial_y','cross_x','cross_y']
ALL=PRIMARY+EXTRA
OUT=ROOT/'results'


def write(label,rows):
    write_csv(OUT/('microwave_'+label+'.csv'),pd.DataFrame(rows))


def expand(y):
    return np.concatenate([y,y[:,2:4]-y[:,:1]],axis=1)


def prepare(d,off=False):
    core,edge,clear,outer,loose,halo=d['flags'].T
    eligible=np.column_stack([clear,clear&outer]) if off else np.column_stack([core,edge])
    return eligible,expand(d['value'])


def controls(data):
    x,y=zip(*(prepare(d,True) for d in data[1:]))
    valid=np.stack(x)
    counts=valid.sum(axis=0)
    def field(z):
        return z[...,np.array([0,1,0,0])]
    total=(field(valid)[:,:,None,:]*np.stack(y)).sum(axis=0)
    return counts,total/np.maximum(field(counts)[:,None,:],1.)


def groupings(k,z):
    ab,col,row=k
    return dict(core_AB=[(ab,z[:,:,0])],edge_AB=[(ab,z[:,:,1])],
                core_mean=[(None,z[:,:,0])],edge_mean=[(None,z[:,:,1])],
                radial=[(col,z[:,:,2]),(row,z[:,:,3])],
                transverse=[(col,z[:,:,3]),(row,-z[:,:,2])],
                radial_x=[(col,z[:,:,2])],radial_y=[(row,z[:,:,3])],
                cross_x=[(col,z[:,:,3])],cross_y=[(row,z[:,:,2])])


def evaluate(out,t,valid,z,case,width=6.,offset=0.,tests=ALL):
    labels=s.class_labels(t)
    block=s.rs.sky_blocks(t.ra.values,t.dec.values,width,offset)
    for test,parts in groupings(labels,z).items():
        if test not in tests:
            continue
        use=valid[:,int(test.startswith('edge'))]
        rows=[(k[use] if k is not None else None,y[use]) for k,y in parts]
        primary=(case=='main' and test in PRIMARY)
        stats,(code,w,v)=s.table(block[use],rows,primary=2 if primary else 0)
        base=dict(test=test,case=case,width=width,offset=offset,fields=use.sum(),
                  A=(labels[0][use]==0).sum(),B=(labels[0][use]==1).sum())
        for j,(name,row) in enumerate(zip(NAMES,stats,strict=True)):
            data=dict(**base,map=name,**row)
            out['estimates'].append(data)
            if primary and j<2:
                out['test'].append(data.copy())
        if primary:
            for k,b in enumerate(code):
                line=dict(test=test,block=b,terms=len(parts))
                for j in range(len(parts)):
                    line.update({'w'+str(j):w[k,j],'y'+str(j):v[k,j,0],'t'+str(j):v[k,j,1]})
                out['blocks'].append(line)


def profiles(t,d):
    valid,z=prepare(d)
    block=s.rs.sky_blocks(t.ra.values,t.dec.values)
    active=s.class_labels(t)[0]
    radial=expand(d['radial'])
    records=[]
    for key,keep,rings in [('core',valid[:,0],range(6)),('matched_core',valid[:,1],range(6)),
                           ('edge',valid[:,1],range(8,16))]:
        y=radial[keep][:,:,rings].reshape(keep.sum(),-1)
        for label,group in [('AB',active[keep]),('mean',None)]:
            stats,_=s.table(block[keep],[(group,y)])
            for k,row in enumerate(stats):
                a,b=divmod(k,len(rings))
                lo=rings[b]/2.
                records.append(dict(region=key,test=label,map=NAMES[a],low_arcmin=lo,
                    high_arcmin=lo+.5,fields=keep.sum(),**row))
    return records


def selections(t,data):
    ab,_,_=s.class_labels(t)
    out=[]
    for key,d in zip(m.LABELS,data,strict=True):
        for j,flag in enumerate(m.FLAGS):
            k=d['flags'][:,j]
            out.append(dict(case=key,flag=flag,fields=len(t),retained=k.sum(),
                           A=(k&(ab==0)).sum(),B=(k&(ab==1)).sum()))
    return out


def run():
    t,data=m.collect()
    out=dict(test=[],estimates=[],blocks=[],profiles=profiles(t,data[0]),sampling=selections(t,data))
    ok,z=prepare(data[0])
    evaluate(out,t,ok,z,'main')
    for width,offset in [(3.,0.),(6.,3.),(12.,0.),(18.,9.)]:
        evaluate(out,t,ok,z,'grid',width,offset,PRIMARY)
    n,off=controls(data)
    for nmin in [1,2,4]:
        both=ok&(n>=nmin)
        for key,value in [('matched',z),('control',off),('paired',z-off)]:
            evaluate(out,t,both,value,key+str(nmin))
    for key,d in zip(m.LABELS[1:],data[1:],strict=True):
        use,v=prepare(d,True)
        evaluate(out,t,use&ok,v,'control_'+key,tests=PRIMARY)
    keep=np.column_stack([ok[:,1]]*2)
    evaluate(out,t,keep,z,'same_fields')
    for idx in [4,5]:
        use=ok.copy()
        use[:,1]=data[0]['flags'][:,idx]
        evaluate(out,t,use,z,m.FLAGS[idx],tests=['edge_AB','edge_mean'])
    regions={'west':t.lon.values>=180.,'east':t.lon.values<180.,
             'north':t.dec.values>=-20.,'south':t.dec.values< -20.,
             'high':abs(t.lat.values)>=40.,'low':abs(t.lat.values)<40.}
    for key,k in regions.items():
        evaluate(out,t,ok&k[:,None],z,key)
    for frac in [.001,.01]:
        clipped=z.copy()
        for j in range(z.shape[2]):
            sel=ok[:,int(j==1)]
            x=z[sel,:,j]
            lo,hi=np.quantile(x,[frac,1.-frac],axis=0)
            clipped[:,:,j]=np.clip(z[:,:,j],lo,hi)
        evaluate(out,t,ok,clipped,'winsor_'+str(frac))
    if len(out['test'])!=8:
        raise ValueError('primary family')
    for row,h in zip(out['test'],s.rs.holm([v['p'] for v in out['test']])):
        row['holm']=h
    for key,rows in out.items():
        write(key,rows)
    print(pd.DataFrame(out['test'])[['test','map','fields','blocks','value','se','lo95','hi95',
               'p','holm']].to_string(index=False))


if __name__=='__main__':
    run()
