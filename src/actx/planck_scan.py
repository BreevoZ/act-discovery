"""X2c. Cost of inspecting multiple sharp high-L cutoffs and shared directions."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from .planck_window import ORDER,grid,read,MAPS,ORDERS,OUT
from .planck_signs import whiten,simulations,holm

DRAWS=99999
SEED=4431503


def pooled(z):
    """Average same-order contrasts in proportion to inverse uncentered regional variance."""
    prec=1./np.sum(z*z,axis=0)
    v=z@(prec/prec.sum())
    s=np.linalg.norm(v)
    return v[:,None]/s,v.sum(),s


def suite(table,channels=MAPS,*,subtract=True):
    filters=grid()
    fields=[]
    mats=[]
    loc=[]
    for j,p in enumerate(channels):
        gap=table[:,:,2*j]-table[:,:,2*j+1] if subtract else table[:,:,j]
        a=gap@np.array(list(filters.values())).T
        windows=dict(zip(filters,a.transpose(2,0,1)))
        for name,z in windows.items():
            u,_=whiten(z)
            mats.append(u)
            fields.append(dict(field=p,band=name,direction='joint',df=u.shape[1]))
            for t,order in enumerate(ORDERS):
                w,y,s=pooled(z[:,t::len(ORDERS)])
                fields.append(dict(field=p,band=name,direction=order,df=1,value=y,scale=s,t=y/s))
                mats.append(w)
            for h,(sample,order) in enumerate(ORDER):
                l=z[:,h]
                loc.append(dict(field=p,band=name,sample=sample,ordering=order,
                                value=l.sum(),scale=np.linalg.norm(l),t=l.sum()/np.linalg.norm(l)))
        u,_=whiten(np.column_stack([windows['low'],windows['middle']]))
        mats.append(u)
        fields.append(dict(field=p,band='low+middle',direction='joint',df=u.shape[1]))
    return pd.DataFrame(fields),mats,pd.DataFrame(loc)


def calibrate_by_family(q,meta):
    """Single-step minimum rank under the joint sign model, by direction and overall."""
    minimum=np.full(len(q),len(q),dtype=np.int32)
    p=np.zeros(q.shape[1])
    within=np.zeros_like(p)
    field=np.zeros_like(p)
    for direc in meta.direction.unique():
        sel=meta.direction==direc
        rankmin=np.full(len(q),len(q),dtype=np.int32)
        for mode in meta.field.unique():
            ix=np.flatnonzero(sel&(meta.field==mode))
            ranks=rankdata(-np.round(q[:,ix],10),axis=0,method='max').astype(np.int32)
            local=ranks.min(axis=1)
            field[ix]=np.mean(local[:,None]<=ranks[0],axis=0)
            p[ix]=ranks[0]/len(q)
            rankmin=np.minimum(local,rankmin)
        within[sel]=np.mean(rankmin[:,None]<=np.rint(p[sel]*len(q)),axis=0)
        minimum=np.minimum(minimum,rankmin)
    global_p=np.searchsorted(np.sort(minimum),np.rint(p*len(q)),side='right')/len(q)
    return meta.assign(Q=q[0],p=p,p_field=field,p_direction=within,p_full=global_p,holm=holm(p))


def run():
    t=monotonic()
    _,table=read()
    meta,h,loc=suite(table)
    print('grid',len(h),sum(z.shape[1] for z in h),flush=True)
    q=simulations(h,DRAWS,SEED)
    print('signs',round(monotonic()-t,1),flush=True)
    out=calibrate_by_family(q,meta)
    out['draws']=DRAWS
    out['seed']=SEED
    print(out.nsmallest(10,'p').round(6).to_string(index=False))
    print(out[(out.field=='MV')&out.band.isin(['400','long'])].round(6).to_string(index=False))
    out.to_csv(OUT/'pr4_scan_joint.csv',index=False,float_format='%.12g')
    loc.to_csv(OUT/'pr4_scan_local.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
