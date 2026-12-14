"""Z125c. Exact binomial leave-one-out test on the original native rows."""
from contextlib import ExitStack
from fractions import Fraction
from math import comb,sqrt
import numpy as np
from astropy.io import fits
from . import act_filter_precision_band as b, act_filter_translate as t

a,im,k=b.a,t.im,b.k
STENCIL=tuple((-1)**j*comb(24,j) for j in range(25))
L1=1<<24
CENTER=comb(24,12)
SCALE=k.UNIT*L1
DEGREES=(3750,4000,4250,4500,5000,5500,6000)
MULTIPLES=(1,2,4,8,16,32,64)


def budget(ell,den):
    """Boundary for B = 1/den and h <= 355/(113*21600) rad."""
    if not isinstance(ell,int) or not 0<=ell<=21600 or den<1:
        raise ValueError('edge or cap')
    x=(Fraction(ell*355,113*21600)**24)*k.UNIT/den
    return k.ceilratio(x.numerator,x.denominator)


def contributions(raw):
    if raw.ndim!=2 or raw.shape[1]!=25:
        raise ValueError('24 surrounding rows and target')
    val,rad=k.scaled(raw)
    w=np.array(STENCIL,dtype=object)
    return abs(val@w),rad@abs(w)


def sample(ra,dec,image,masks):
    col,row,d,_=a.layout(ra,dec)
    use=d<=a.CAP
    x,y=col[use],row[use]
    rows=y[:,None]+np.arange(-12,13)
    if not im.masks_at(masks,x[:,None],rows)[1].all():
        raise ValueError('tap failed')
    raw=image[rows,x[:,None]]
    v,r=contributions(raw)
    return x,y,raw,v,r


def check_max(area,score,radius,raw,x,y):
    # Compare against the prior leave-one-out errors in 1e-6 y.
    table=a.pd.read_csv(a.ROOT/'results'/'act_filter_rowcheck_pixels.csv')
    p=table[(table.area==area)&(table['case']=='gap24')].iloc[0]
    maximum=max(score)
    i=int(score.argmax())
    peak=maximum/(k.UNIT*CENTER)
    rms=sqrt((score*score).sum()/(len(score)*(k.UNIT*CENTER)**2))
    if len(score)!=p.pixels:
        raise ArithmeticError('pixel uses')
    np.testing.assert_allclose([peak,rms],[p.peak*1.e-6,p.rms*1.e-6],
                               rtol=2.e-8,atol=4.e-20)
    v,r,_=b.independent(raw,kernel(),1)
    if (abs(v),r)!=(maximum,radius[i]):
        raise ArithmeticError('different rounding decode')
    c=budget(4000,1000)
    slack=maximum-radius[i]-c
    return dict(area=area,pixels=len(score),x=x,y=y,digest=b.digest(raw),
         maximum=str(maximum),radius=str(radius[i]),band=str(c),gap=str(slack),divisor=str(SCALE),
         peak=peak,rms=rms,error=peak-p.peak*1.e-6,rmsdiff=rms-p.rms*1.e-6,
         lower=max(slack,0)/SCALE,ratio=maximum/radius[i])


def kernel():
    return k.Kernel(4000,12,0,24,STENCIL,L1,budget(4000,1000))


def analyze(ra,dec,area,image,masks):
    order=np.argsort(dec,kind='stable')
    scores=[]
    radii=[]
    peak=-1
    for start in range(0,len(ra),48):
        i=order[start:start+48]
        x,y,raw,val,rad=sample(ra[i],dec[i],image,masks)
        j=val.argmax()
        if val[j]>peak:
            peak=val[j]
            site=(raw[j].copy(),x[j],y[j])
        scores.append(val)
        radii.append(rad)
    score=np.concatenate(scores)
    radius=np.concatenate(radii)
    observed=check_max(area,score,radius,*site)
    print(observed,flush=True)
    results=[]
    for times in MULTIPLES:
        slack=score-times*radius
        maximum=max(slack)
        for den in (1000,1):
            for ell in DEGREES:
                if times>1 and ell!=4000:
                    continue
                model=budget(ell,den)
                count=(slack>model).sum()
                results.append(dict(area=area,degree=ell,cap=1./den,multiple=times,
                                  pixels=len(slack),positive=count,share=count/len(slack),
                                  lower=max(maximum-model,0)/SCALE,bound=model/SCALE))
    return observed,results


def run():
    samples=a.collect()
    a.pr.check_inputs(a.z.a.e.FILES+[t.SOURCE])
    peaks=[]
    rows=[]
    with ExitStack() as stack:
        _,masks=im.x.load(stack)
        image=stack.enter_context(fits.open(im.x.raw(t.SOURCE),memmap=True))[0]
        im.grid(image.header,t.SOURCE)
        for area in t.f.AREAS:
            v,ra,dec=t.observed(samples,area)
            summary,check=analyze(ra,dec,area,image.data,masks)
            peaks.append(summary)
            rows+=check
    a.write('precision_local',rows)
    a.write('precision_holdout',peaks)


if __name__=='__main__':
    run()
