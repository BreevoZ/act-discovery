"""Z123. Cross-fitted ACT stacks under mixtures of angular mark spectra."""
from dataclasses import dataclass
import numpy as np
from . import act_filter_stack_kernel as k,act_filter_robust_signal as r

a,f,e,q=k.a,k.f,k.e,k.q
CASES=['main','root','anchor']


@dataclass
class Frame:
    anchors: np.ndarray
    sites: np.ndarray
    index: np.ndarray
    per: np.ndarray
    fold: np.ndarray
    x: np.ndarray

    def values(self,weights):
        return np.column_stack([self.x[:,0],np.einsum('ij,ij->i',self.x,weights[self.fold])])

    def inputs(self,y,case,keep=None):
        """Positive weights sum to one for all retained directions together."""
        if keep is None:
            keep=np.ones(len(self.anchors),bool)
        if case not in CASES:
            raise ValueError('case')
        use=keep[self.index]
        den=np.sqrt(self.per) if case=='root' else self.per
        w=1./den[use]
        w/=w.sum()
        z=y[use]
        sig=z*w[:,None]
        if case=='anchor':
            return self.anchors[keep],f.rowsum(sig,self.index[use],len(keep))[keep]
        return self.sites[use],sig


def frame(data,area,v):
    w,t,g,rec=data
    keep=g.any(axis=1)&a.sample.sky(w,area)
    ra,dec=a.z.directions(w[keep].reset_index(drop=True))
    np.testing.assert_array_equal(v.ra,ra[:,0])
    i=np.nonzero(v.test)[0]
    x=e.contrasts(v.x,v.d[:,:,1])[v.test]
    return Frame(k.w.loc(ra[:,0],dec[:,0]),k.w.loc(ra[:,1:][v.test],dec[:,1:][v.test]),
          i,v.test.sum(axis=1)[i],v.fold()[i],x)


def summarize(g,key):
    b=k.bands(g)
    raw=k.ratio(b)
    peak=raw.argmax()
    row=dict(**key,independent=raw[0],bound=raw[peak],start=np.r_[0,k.BANDS][peak],
             floor=k.white_floor(b[1:],g[-1]),A=g[-1,0],V=g[-1,1],
             rho=g[-1,2]/np.sqrt(g[-1,0]*g[-1,1]))
    components=[]
    for low,x,z in zip(np.r_[0,k.BANDS],b,raw,strict=True):
        components.append(dict(**key,low=low,high=2*low-1,A=x[0],V=x[1],cross=x[2],
                     ratio=x[1]/x[0],bound=z,ref_scale=x[0]/g[-1,0],trial_scale=x[1]/g[-1,1]))
    return row,components


def analyze(data,area,layer):
    label=a.MAPS[layer]
    v=f.panel(data,area,layer)
    fr=frame(data,area,v)
    w,power=r.tables(area,label)
    y=fr.values(w[:,0])
    out={name:[] for name in ['main','components','range','window','direct']}
    for case in CASES:
        loc,m=fr.inputs(y,case)
        g=k.gram(loc,m)
        key=dict(area=area,layer=label,case=case)
        if case=='root':
            np.testing.assert_allclose(g[-1,1]/g[-1,0],power[0],rtol=1.e-10)
        row,comp=summarize(g,key)
        row['primary']=int(case=='main' and layer<2)
        out['main'].append(row)
        out['components']+=comp
        for low in [0,1,8,16,k.FIRST,64,128,256,512]:
            out['range'].append(dict(**key,**k.summarize(g,low)))
        if case=='main':
            for l,(A,V,cov) in enumerate(g[:-1]):
                out['window'].append(dict(**key,ell=l,A=A,V=V,cross=cov,bound=V/A/k.BASE))
            choose=np.linspace(0,len(m)-1,191,dtype=int)
            deg=np.unique([0,1,31,32,512,1023,k.summarize(g,k.FIRST)['degree']])
            direct=k.direct(loc[choose],m[choose],deg)
            test=k.gram(loc[choose],m[choose],threads=1)
            err=np.max(abs(test[deg]-direct),axis=1)/test[-1,:2].max()
            if err.max()>2.e-10:
                raise ArithmeticError('sampled sky accuracy')
            for l,error in zip(deg,err,strict=True):
                out['direct'].append(dict(**key,ell=l,sites=len(choose),error=error))
            print(area,label,'bands',k.ratio(k.bands(g)).round(4),k.summarize(g,k.FIRST),flush=True)
    return out


def run():
    data=a.collect()
    out=[analyze(data,area,j) for area in f.AREAS for j in range(len(a.MAPS))]
    for tag in out[0]:
        rows=f.pd.DataFrame([t for block in out for t in block[tag]])
        if tag=='main' and rows.primary.sum()!=4:
            raise ValueError('primary count')
        a.write('stack_'+tag,rows)


if __name__=='__main__':
    run()
