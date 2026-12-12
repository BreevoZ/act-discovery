"""W3b. Test the rank of split-sample sky covariance and transfer of tracer response."""
from time import monotonic
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .tracer_sky import file,MOMENTS,settings,SETS,SPLITS
from .tracer_pair import OUT,optical,load,anchors
from .tracer_compare import measure
from .conditional_analysis import covariance,fieller,holm


def sky(v,n,minimum=8):
    """Sum over anchor and stochastic split, keeping the geographic cell."""
    valid=(v[...,0]>=minimum)&(n[...,None]>0)
    w=n[...,None]*valid
    m=v[...,1:]
    size=w.sum(axis=(1,2))
    sums=(m*w[...,None]).sum(axis=(1,2))
    if size.sum()<=0:
        raise ValueError('No supported grid')
    beta=sums.sum(axis=0)/size.sum()
    scores=(sums-size[:,None]*beta)/size.sum()
    return beta,scores,size


def characterize(M,S):
    """Estimate relative responses and coherence without projecting to the PSD cone."""
    r,c,e=M[:3]
    dr,dc,de=S[:,:3].T
    V=covariance(S)
    g=len(S)
    ortho=r*e-c*c
    dO=dr*e+de*r-2*c*dc
    se=np.sqrt(covariance(dO))
    rec=dict(det=ortho,det_se=se,det_t=ortho/se,det_p=2.*student.sf(abs(ortho/se),g-1))
    if r>0. and e>0.:
        rho=c/np.sqrt(r*e)
        d=dc/np.sqrt(r*e)-.5*rho*(dr/r+de/e)
        rec.update(rho=rho,rho_se=np.sqrt(covariance(d)))
    for j,k in enumerate(MOMENTS[:len(M)]):
        rec.update({k:M[j],k+'_se':np.sqrt(V[j,j])})
    for j,k in enumerate(['red','elg']):
        x,y=M[j:j+2]
        if y==0:
            continue
        t=x/y
        ds=(S[:,j]-t*S[:,j+1])/y
        kind,a,b=fieller(x,y,V[j:j+2,j:j+2],g)
        rec.update({k+'_ratio':t,k+'_ratio_se':np.sqrt(covariance(ds)),k+'_kind':kind,k+'_lo':a,k+'_hi':b})
    return rec


def coupling(K,S,D,T):
    out=[]
    g=len(S)
    for i,key in enumerate(['red','elg']):
        a,b=K[i:i+2]
        da,db=S[:,i:i+2].T
        x,y=D
        dx,dy=T.T
        m=b*x-a*y
        z=b*dx+x*db-a*dy-y*da
        se=np.sqrt(covariance(z))
        fixed=np.sqrt(covariance(b*dx-a*dy))
        cross=np.sqrt(covariance(x*db-y*da))
        row=dict(instrument=key,red=x,elg=y,groups=g,moment=m,se=se,stat=m/se,
                 p=2.*student.sf(abs(m/se),g-1),fixed_se=fixed,calibration_se=cross)
        if b:
            residual=m/b
            sigma=np.sqrt(covariance((z-residual*db)/b))
            row.update(residual=residual,residual_se=sigma)
        out.append(row)
    return out


def read(tag,nside):
    with np.load(file(tag,nside)) as f:
        np.testing.assert_equal(f['fields'],MOMENTS)
        np.testing.assert_equal(f['labels'],list(settings(nside)))
        return tuple(f[name] for name in ['values','n','directions','regions','z0'])


def slices(tag,base,z0):
    if not base:
        return
    mid=round(sum(SETS[tag][2:])*.5,6)
    # Restrict calibration and matched sets to entire anchors, including the bin straddling mid.
    yield 'lower',z0<mid,lambda q:anchors(q.z.values)<mid
    yield 'upper',z0>=mid,lambda q:anchors(q.z.values)>=mid


def run():
    start=monotonic()
    rows=[]
    response=[]
    scores=[]
    split=[]
    a=optical()
    for tag in SETS:
        for nside in (256,128):
            x,n,count,regions,z0=read(tag,nside)
            for j,(label,(ring,color,scramble,bound)) in enumerate(settings(nside).items()):
                base=label=='field' and nside==256
                cases=[(label,np.ones(len(z0),bool),None),*slices(tag,base,z0)]
                for name,z,sub in cases:
                    key=dict(survey=tag,nside=nside,case=name)
                    sky_v=x[j][:,z]
                    opt=n[j][:,z]
                    M,H,size=sky(sky_v,opt)
                    ok=size>0.
                    h=H[ok]
                    rec=characterize(M,h)
                    rows.append(dict(**key,**rec,regions=ok.sum(),area_pix=count.sum(),eligible=opt.sum(),
                                     common=size.sum()/SPLITS,mean_directions=sky_v[...,0].mean()))
                    if base and sub is None:
                        for k in range(SPLITS):
                            m,s,l=sky(sky_v[:,:,k:k+1],opt)
                            co=characterize(m,s[l>0.])
                            split.append(dict(**key,split=k,**co))
                    if scramble or name in ('populated','dense'):
                        continue
                    q,y,b=load(a,tag,weight=color)
                    r,g=measure(q,y,b,ring=ring,sub=sub(q) if sub is not None else None)
                    assert r['n']==opt.sum()
                    D=np.array([r['red'],r['elg']])
                    f=pd.DataFrame(h,columns=MOMENTS,index=regions[ok])
                    joint=f.join(g.set_index('block')[['red','elg']],how='outer').fillna(0.)
                    scores.append(joint.rename_axis('block').reset_index().assign(**key))
                    A=joint[MOMENTS].values
                    T=joint[['red','elg']].values
                    out=coupling(M,A,D,T)
                    response.extend(dict(**key,**p) for p in out)
                    if base:
                        print(key,'K',M[:3],'ratios',rec.get('red_ratio'),rec.get('elg_ratio'),
                              'rho',rec.get('rho'),'t',np.round([p['stat'] for p in out],2),flush=True)
            print(tag,nside,round(monotonic()-start,2),flush=True)
    tab=pd.DataFrame(response)
    mask=(tab['case']=='field')&(tab.nside==256)
    assert mask.sum()==4
    tab.loc[mask,'holm']=holm(tab.loc[mask,'p'].values)
    for key,v in dict(calibration=pd.DataFrame(rows),coupling=tab,split=pd.DataFrame(split),
                     covariance=pd.concat(scores)).items():
        v.to_csv(OUT/f'tracer_{key}.csv',index=False,float_format='%.12g')


if __name__=='__main__':
    run()
