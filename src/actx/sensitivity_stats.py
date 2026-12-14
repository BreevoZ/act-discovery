"""Z37. Sensitivity of the observed-catalog correction, across models and support."""
import numpy as np
from scipy.stats import t as student
from . import sensitivity_fit as h,thin_scan as scan
from .inference import group_sum

poly,t,s,a=h.poly,h.t,h.s,h.a
FIELDS=s.PRIMARY
SEED=853936
FILES=['spectrum','limits','track','derivative','grid','simultaneous','pixel']


def scan_one(obj,model):
    p=obj.problem
    target,power,args=h.moments(obj,np.ones(len(p.block)))
    first,delta,eig=poly.coefficients(*args,verify=True)
    maximum=eig.max()
    cutoff=1./maximum
    positive=h.with_sky(args,power)
    if (positive>cutoff+1.e-10).any():
        raise ArithmeticError('Schur bound')
    family=np.array([[poly.Track(first[j,k],delta[j,k],eig) for k in range(len(FIELDS))]
                         for j in range(len(h.CASES))],dtype=object)
    for k,field in enumerate(FIELDS):
        yield 'spectrum',dict(model=model,field=field,features=p.gram.shape[1],groups=len(power),
            min_lambda=eig.min(),max_lambda=maximum,critical_t=cutoff,p_floor=max(1.-cutoff,0.),
            with_sky=positive[k],direction_at_half=1.-.5*maximum)
    for j,case in enumerate(h.CASES):
        for k,field in enumerate(FIELDS):
            r=family[j,k]
            goal=target[j,k]
            for domain,stop in [('main',.5),('extended',min(.999999,.9*cutoff)),
                                ('stress',min(.999999,.99*cutoff))]:
                if stop*maximum>=1.-poly.FLOOR:
                    continue
                bounds=r.range(stop)
                status,root=r.witness(goal,bounds)
                first_deriv,second_deriv=r.derivatives(0.)
                yield 'limits',dict(model=model,case=case,field=field,domain=domain,t_max=stop,
                       floor=1.-stop*maximum,initial=r.base,observed=goal,change=r.value(stop)-r.base,
                       slope=first_deriv,second=second_deriv,final=r.value(stop),valid_sky=int(stop<positive[k]),
                       min_gap=goal-bounds['maximum'],gap_floor=goal-bounds['upper'],
                       max_gap=goal-bounds['minimum'],status=status,cross_t=root if root is not None else -1.,
                       **bounds)
    original=None
    tracks=[]
    for x in h.GRID:
        if x*maximum>=1.-poly.FLOOR:
            continue
        val,info=h.changes(obj,x)
        if x==0.:
            original=val
        shifted=val['pred']-original['pred']
        rmat=val['fit']-original['pred']
        vals=np.array([[item.value(x) for item in row] for row in family])
        meta=dict(model=model,t=x,p=1.-x)
        checks=h.check(obj,x,val,vals)
        yield 'derivative',dict(**meta,**checks)
        for k,field in enumerate(FIELDS):
            yield 'pixel',dict(**meta,field=field,gain=val['gain'].value[k],
                   se=s.se(val['gain'].score[:,k]),scaled_floor=info['low'],
                   condition=info['condition'],relative_floor=1.-x*maximum,within_sky=int(x<positive[k]))
        for j,case in enumerate(h.CASES):
            for k,field in enumerate(FIELDS):
                extra={}
                for key,term in [('pred',val['pred']),('observed',val['observed']),('gap',val['gap']),
                        ('change',shifted),('refit',rmat),('projection',val['contact'])]:
                    extra[key]=term.value[j,k]
                    extra[key+'_se']=s.se(term.score[:,j,k])
                yield 'track',dict(**meta,case=case,field=field,**extra)
        if model=='base':
            tracks.append((x,val['gap'],shifted))
    if model=='base':
        yield from intervals(p.block,tracks)


def intervals(block,tracks):
    gaps=[(x,field,g.value[0,i],g.score[:,0,i]) for x,g,_ in tracks
           for i,field in enumerate(FIELDS)]
    labels=np.array([v for _,_,v,_ in gaps])
    u=np.array([v for _,_,_,v in gaps]).T
    for q,(width,offset) in enumerate(s.geo.GEO):
        group=s.geo.merge_blocks(block,width,offset)
        meta=dict(width=width,offset=offset)
        scores=group_sum(u,group)
        for row,(x,field,_,_) in zip(scan.simultaneous(labels,scores,seed=SEED+q),gaps,strict=True):
            yield 'simultaneous',dict(**meta,t=x,p=1.-x,field=field,**row)
        for x,gap,change in tracks:
            for name,y in [('gap',gap),('change',change)]:
                if name=='change' and x==0.:
                    continue
                v=group_sum(y.score[:,0],group)
                g=len(v)
                err=s.se(v)
                critical=student.ppf(.975,g-1)
                for j,field in enumerate(FIELDS):
                    z=y.value[0,j]
                    stat=z/err[j]
                    yield 'grid',dict(**meta,t=x,p=1.-x,field=field,term=name,groups=g,
                         value=z,se=err[j],stat=stat,two=2.*student.sf(abs(stat),g-1),
                         lower=z-critical*err[j],upper=z+critical*err[j],
                         peak=abs(v[:,j]).max()/err[j])


def run():
    ref,z=t.m.collect()
    rows={f:[] for f in FILES}
    for key in h.MODELS:
        obj=h.observed(ref,z,key)
        for name,row in scan_one(obj,key):
            rows[name].append(row)
        print('sensitivity results',rows['spectrum'][-2],flush=True)
    a.finish(rows,'sensitivity_')


if __name__=='__main__':
    run()
