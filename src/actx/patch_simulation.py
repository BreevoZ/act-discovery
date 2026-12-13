"""Z22. Shared-noise calibration and controlled angular and target injections."""
import numpy as np
import pandas as pd
from scipy.stats import t as student
from . import patch_stats as ps
from .shell_injection import decisions
from .compact import write_csv
from .inference import group_sum

d,px=ps.d,ps.px
DRAWS=8192
SEED=371708
MODELS=['noise','matched_patch','patch_B','boundary','slope','wave15','wave60']
TESTS=['baseline','local','half','change']


def inputs(z):
    """Keep common six-degree block identity for all hypotheses."""
    blocks=z['block']
    n=len(blocks)
    exposure=np.zeros((n,2,6))
    obs=np.zeros_like(exposure)
    mode=np.zeros((n,2,6,len(px.WAVE),px.DIRECTIONS,2))
    for i,role in enumerate(d.POOLS):
        b,w,x,y,u,v=ps.combine(z,role,0,px.PRIMARY)
        idx=np.searchsorted(blocks,b)
        k=slice(2*i,2*i+2)
        exposure[idx,:,k]=np.column_stack([x,y])[:,:,None]
        obs[idx,:,k]=np.stack([u[:,:2,0],v[:,:2,0]],axis=1)
        values=z['wave'][:,ps.INDEX[role]].sum(axis=1)
        mode[:,:,k]=values[:,[0,d.WAVE_GRIDS.index(px.PRIMARY)]][:,:,None]
    means=obs.sum(axis=0)/exposure.sum(axis=0)
    noise=obs-exposure*means
    np.testing.assert_allclose(noise.sum(axis=0),0.,atol=1.e-7)
    gram=z['gram'][:,0,px.PRIMARY]
    rhs=obs[:,0].sum(axis=0).reshape(3,2)
    coeff=np.linalg.solve(gram.sum(axis=0),rhs)
    pattern=gram@coeff
    np.testing.assert_allclose(pattern.sum(axis=0),rhs,rtol=1.e-11)
    return blocks,exposure,noise,pattern,mode


def injected(tag,exp,pattern,wave,rng,draws):
    if tag in ['wave15','wave60']:
        w=list(px.WAVE).index(float(tag[4:]))
        k=rng.integers(0,px.DIRECTIONS,draws)
        angle=rng.uniform(0.,2.*np.pi,draws)
        phase=np.stack([np.cos(angle),-np.sin(angle)],axis=1)
        # One continuous field across all sky areas and both maps, 5 microK phase RMS.
        return 5.*np.sqrt(2.)*np.einsum('rbmj,rmj->rbm',
             wave[:,:,:,w,k].transpose(3,0,1,2,4).reshape(draws,len(exp),12,2),
             np.broadcast_to(phase[:,None,:],(draws,12,2))).reshape(draws,len(exp),2,6)
    out=np.zeros_like(exp)
    if tag in ['matched_patch','patch_B']:
        a=pattern.copy()
        if tag=='patch_B':
            a[:,:,1]=a[:,:,0]
        out[:,0]=a.reshape(len(exp),-1)
    elif tag=='boundary':
        # Imposed mean regional scores at the six half-retention nulls.
        out=exp*np.array([.04,.02])[None,:,None]
    elif tag=='slope':
        out=exp*.04
    elif tag!='noise':
        raise ValueError(tag)
    return out[None]


def summarize(value,exp):
    """Re-estimate all means and use the paired residual on every draw."""
    den=exp.sum(axis=0)
    n=(exp>0).sum(axis=0)
    np.testing.assert_array_equal(n[0],n[1])
    df=n[0]-1
    a=value.sum(axis=1)/den
    score=(value-exp[None]*a[:,None])/den[None,None]
    first,second=score.transpose(2,0,1,3)
    se=np.stack([np.linalg.norm(v,axis=1)*np.sqrt((df+1)/df)
                 for v in (first,second,second-.5*first,second-first)],axis=1)
    mean=np.stack([a[:,0],a[:,1],a[:,1]-.5*a[:,0],a[:,1]-a[:,0]],axis=1)
    t=mean/se
    p=student.sf(t,df)
    p[:,3]=2.*student.sf(abs(t[:,3]),df)
    return decisions(p),mean,se


def simulate(inputs,tag,sign_width=6.,width=6.,draws=DRAWS):
    block,exp,noise,pattern,wave=inputs
    # Identical sign draws across sky hypotheses. Independent RNG for wave direction.
    rng=np.random.default_rng((SEED,int(sign_width)))
    rng2=np.random.default_rng(SEED+31)
    k=np.unique(ps.merge_blocks(block,sign_width,0.),return_inverse=True)[1].ravel()
    h=ps.merge_blocks(block,width,0.)
    if width!=6.:
        exp=group_sum(exp,h)
    records=[]
    for i in range(0,draws,128):
        count=min(draws-i,128)
        sign=2.*rng.integers(0,2,(count,k.max()+1))-1.
        signal=injected(tag,inputs[1],pattern,wave,rng2,count)
        z=noise[None]*sign[:,k,None,None]+signal
        if width!=6.:
            z=group_sum(z.transpose(1,0,2,3),h).transpose(1,0,2,3)
        records.append(summarize(z,exp))
    ok,beta,se=(np.concatenate(q) for q in zip(*records))
    data=[]
    for i,method in enumerate(TESTS):
        some=ok[:,i].any(axis=1).mean()
        all_ok=ok[:,i].all(axis=1).mean()
        for j in range(6):
            data.append(dict(scenario=tag,method=method,sign_width=sign_width,width=width,
                 sample=d.POOLS[j//2],field=ps.FIELDS[j%2],trials=draws,
                 value=beta[:,i,j].mean(),sd=beta[:,i,j].std(ddof=1),average_se=se[:,i,j].mean(),
                 rejection=ok[:,i,j].mean(),any_rejection=some,all_rejection=all_ok))
    return data


def run():
    z=inputs(d.collect())
    rows=[]
    for name in MODELS:
        rows.extend(simulate(z,name))
        if name in ['noise','boundary']:
            rows.extend(simulate(z,name,18.,6.))
            rows.extend(simulate(z,name,18.,18.))
    t=pd.DataFrame(rows)
    write_csv(ps.OUT/'patch_simulation.csv',t)
    print(t[(t['sample']=='original')&(t.field=='B')].round(5).to_string(index=False))


if __name__=='__main__':
    run()
