"""Z2c. Apply out-of-region transfer fits to signed and ordinary aperture correlations."""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import t as student
from .ilc_cov import read,NAMES,BANDS
from .ilc_test import fit
from .ilc_adjoint import cross,center,GRID,MODES,PIVOT,OUT
from .measure import sky_blocks
from .velocity_stats import moments,groups,holm

WINDOWS={'main':(1000.,2000.,10000.,13000.),'low':(1000.,1500.,2500.,3000.),
         'robust':(2000.,3000.,8000.,10000.),'wide':(0.,500.,12000.,14000.),
         'cib':(1000.,2000.,8500.,9700.)}
RESIDUALS=['Y_clean','closure']
DIFFERENCES=['Y_minus_S','C_minus_S','Y_minus_C']
VERSIONS=['primary','mask','small','quiet','loud','vertical','horizontal','cov']
INTERPOLATOR=np.stack([np.interp(GRID,BANDS,c) for c in np.eye(len(BANDS))],axis=1)


def window(name):
    a,b,c,d=WINDOWS[name]
    def up(x):
        return .5-.5*np.cos(np.pi*np.clip(x,0.,1.))
    return up((GRID-a)/(b-a))*up((d-GRID)/(d-c))


@lru_cache(maxsize=4)
def data(source):
    return read(source)


def patch_weights(block,cal,version='primary'):
    psize=float(cal['n'])/120.
    lon=(180.-(cal['x']-.5)/120.-psize*.5)%360.
    lat=cal['dec']
    patch=sky_blocks(lon,lat)
    loc=np.array([center(b)[:2] for b in block])
    dist=np.maximum(abs((loc[:,0,None]-lon+180.)%360.-180.),abs(loc[:,1,None]-lat))
    # Exclude the entire cell plus at least one padded chart radius.
    # 6 degree cells have half-width below 3.25 degrees in this belt, pad to 6.5.
    use=dist>=6.5+.5*psize
    m=cal['power']
    if version in ['vertical','horizontal']:
        v=m[:,int(version=='vertical')]
    else:
        v=m.sum(axis=1)
    if version in ['quiet','loud']:
        level=v[:,(BANDS>=8000)&(BANDS<12000),0,0].sum(axis=1)
        choice=(level<np.quantile(level,.25) if version=='quiet'
                   else level>np.quantile(level,.75))
        use&=choice
    weights=cal['weight']*use
    return weights/weights.sum(axis=1,keepdims=True),v,patch


def interpolate(b,method='primary'):
    a=fit(b)
    if method=='cov':
        p=a['p_cov']@INTERPOLATOR.T
        q=a['q_cov']@INTERPOLATOR.T
        g=1.-p*q
    else:
        p=a['p']@INTERPOLATOR.T
        g=a['gamma']@INTERPOLATOR.T
        band=((GRID>0)&(GRID<14000.) if method=='primary' else window('main')>0.)
        if np.min(abs(p[:,band]))<.4:
            raise ValueError('Ill determined transfer in active window')
        q=np.divide(1.-g,p,out=np.zeros_like(g),where=band[None,:])
    return dict(p=p,gamma=g,q=q,q_C=a['q_C']@INTERPOLATOR.T,q_S=a['q_S']@INTERPOLATOR.T)


def calibration(block,version='primary'):
    c=data(version if version in ['small','mask'] else 'primary')
    w,v,k=patch_weights(block,c,version)
    m=np.tensordot(w,v,axes=1)
    return interpolate(m,version),dict(w=w,v=v,patch=k,m=m)


def fields(spec,transfer,name='main'):
    # spectra [region,mode,radius,map,ell]. Sum against the same angular filter.
    B,Y,T,C,S=np.moveaxis(spec,-2,0)
    p,q,g,c,s=(transfer[j][:,None,None,:] for j in ['p','q','gamma','q_C','q_S'])
    W=window(name)
    ans={}
    for label,z in zip(NAMES,[B,Y,T,C,S]):
        ans[label]=z@W
    ans.update(B_minus_T=(B-T)@W,qT=(q*T)@W,pY=(p*Y)@W,
               Y_clean=(Y-q*T)@W,closure=(B-p*Y-g*T)@W,
               B_thermal=((p*Y+(g-1.)*T))@W,qCT=(c*T)@W,C_clean=(C-c*T)@W,
               qST=(s*T)@W,S_clean=(S-s*T)@W,Y_minus_S=(Y-S)@W,
               C_minus_S=(C-S)@W,Y_minus_C=(Y-C)@W)
    # Integrated ratios are correlated and can have singular confidence sets.
    # Retain cross-map uncertainties explicitly instead of forming ratios here.
    np.testing.assert_allclose(ans['B_minus_T']-ans['B_thermal'],ans['closure'],atol=2.e-10)
    return ans


def frame(d,tag,cal,windowname='main',version='primary'):
    b,n=d['block'],d['n']
    m=fields(d['cross'],cal,windowname)
    tab=np.stack(list(m.values()),axis=-1)
    y,S,V=moments(tab.reshape(len(n),-1),n)
    shape=tab.shape[1:]
    y=y.reshape(shape)
    err=np.sqrt(V.diagonal()).reshape(shape)
    r=S.reshape(tab.shape)
    rows=[]
    for j,mode in enumerate(MODES):
        for a,radius in enumerate(d['radii']):
            for i,k in enumerate(m):
                t=y[j,a,i]/err[j,a,i]
                family=None
                if version=='primary' and mode=='signed' and radius==2.1:
                    if windowname=='main' and k in RESIDUALS:
                        family='residual'
                    if windowname=='low' and k in DIFFERENCES:
                        family='resolution'
                rows.append(dict(survey=tag,mode=mode,radius=radius,window=windowname,
                     calibration=version,field=k,n=n.sum(),groups=len(n),value=y[j,a,i],
                     se=err[j,a,i],t=t,p=2.*student.sf(abs(t),len(n)-1),family=family))
    return rows,r,m


def influence(c,transfer,spec,n):
    """Differentiate both transfer residuals with respect to all training patch log-weights.

    The aperture argument has shape [regions, map, ell], in regional totals.
    Return [patch,2] scores for the full-sample means.
    """
    w,m,v=c['w'],c['m'],c['v']
    p,q=transfer['p'],transfer['q']
    Y=spec[:,1]*(window('main')/n.sum())
    T=spec[:,2]*(window('main')/n.sum())
    Tp=np.divide(T,p,out=np.zeros_like(T),where=abs(p)>.1)
    # derivatives of Y-qT, B-pY-gT, in p and gamma
    grad=np.stack([np.stack([Tp*q@INTERPOLATOR,Tp@INTERPOLATOR],axis=2),
                   np.stack([-Y@INTERPOLATOR,-T@INTERPOLATOR],axis=2)],axis=-1)
    u=np.linalg.solve(m[:,:,1:3,1:3],grad)
    a=fit(m)
    beta=np.stack([np.ones_like(a['p']),-a['p'],-a['gamma']],axis=2)
    # δβ_i = K_i^-1 Σ_j w_ij X_j' (B_j - X_j β_i) δlog(w_j).
    chain=(u[:,:, :,None,:]*beta[:,:,None,:,None]).reshape(len(n),-1,2)
    v=v[:,:,1:3,:3].reshape(len(v),-1)
    change=np.stack([((chain[:,:,k]@v.T)*w).sum(axis=0) for k in range(2)],axis=1)
    np.testing.assert_allclose(change.sum(axis=0),0.,atol=1.e-12)
    return change


def paired(d,tag,cal,meta,scores,ans):
    b,n=d['block'],d['n']
    r=d['radii'].tolist().index(2.1)
    cols=[list(ans).index(k) for k in RESIDUALS]
    for a,mode in enumerate(MODES):
        H=scores[:,a,r][:,cols]
        A=influence(meta,cal,d['cross'][:,a,r],n)
        M=np.stack([ans[k][:,a,r] for k in RESIDUALS],axis=1).sum(axis=0)/n.sum()
        blocks=np.union1d(b,meta['patch'])
        Z=np.zeros((len(blocks),4))
        Z[np.searchsorted(blocks,b),:2]=H
        np.add.at(Z[:,2:],np.searchsorted(blocks,meta['patch']),A)
        for key,g in groups(Z,blocks):
            power=(g*g).sum(axis=0)
            for i,k in enumerate(RESIDUALS):
                # Re-group the estimation and training contributions together.
                joint=g[:,i]+g[:,2+i]
                scale=np.sqrt(len(g)/(len(g)-1))
                se=np.linalg.norm(joint)*scale
                yield dict(survey=tag,mode=mode,field=k,**key,groups=len(g),value=M[i],
                      fixed=scale*np.sqrt(power[i]),cal_only=scale*np.sqrt(power[2+i]),
                      combined=se,t=M[i]/se,p=2.*student.sf(abs(M[i]/se),len(g)-1))


def measure(tag):
    d=cross(tag)
    rows=[]
    check=[]
    geography=[]
    bands=[]
    for version in VERSIONS:
        f,c=calibration(d['block'],version)
        a,r,m=frame(d,tag,f,'main',version)
        if version=='primary':
            geography.extend(paired(d,tag,f,c,r,m))
            for key in WINDOWS:
                if key=='main':
                    continue
                a.extend(frame(d,tag,f,key,version)[0])
            rows.extend(a)
            for i,l in enumerate(GRID):
                if l>=14000 or l==0 or l%500:
                    continue
                for k,coef in f.items():
                    t=coef[:,i]
                    bands.append(dict(survey=tag,ell=l,field=k,min=t.min(),max=t.max(),mean=t.mean(),sd=t.std()))
            if tag=='lrg':
                other=cross(tag,'fine')
                np.testing.assert_equal(other['block'],d['block'])
                r=d['radii'].tolist().index(2.1)
                for key in WINDOWS:
                    a1=fields(d['cross'][:,:,r:r+1],f,key)
                    a2=fields(other['cross'],f,key)
                    for k in a1:
                        u,s,V=moments((a1[k]-a2[k])[:,:,0],d['n'])
                        for j,mode in enumerate(MODES):
                            check.append(dict(survey=tag,mode=mode,window=key,field=k,
                               main=a1[k][:,j,0].sum()/d['n'].sum(),shift=u[j],se=np.sqrt(V[j,j])))
        else:
            rows.extend(z for z in a if z['radius']==2.1 and z['field'] in RESIDUALS+['qT','pY','C_clean'])
    for k,v in [('aperture',rows),('calibration',bands),('charts',check),('regions',geography)]:
        for t in v:
            yield k,t


def main():
    out={}
    for tag in PIVOT:
        for name,row in measure(tag):
            out.setdefault(name,[]).append(row)
    a={k:pd.DataFrame(v) for k,v in out.items()}
    f=a['aperture']
    for family,expected in [('residual',6),('resolution',9)]:
        m=f.family==family
        assert m.sum()==expected
        f.loc[m,'holm']=holm(f.loc[m,'p'].values)
    for key,t in a.items():
        t.to_csv(OUT/f'ilc_{key}.csv',index=False,float_format='%.12g')
    print(f[f.family.notna()][['survey','field','value','se','t','p','holm']].round(7).to_string(index=False))
    keep=(f.survey=='lrg')&(f.calibration=='primary')&(f.window=='main')&(f.radius==2.1)
    print(f[keep].pivot(index='field',columns='mode',values=['value','se','t']).round(6))


if __name__=='__main__':
    main()

