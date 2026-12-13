"""Z28c. Sign tests of the whole projective circle for the preregistered contrasts."""
import numpy as np
import pandas as pd
from . import moving_stats as s,radius_sign as sign
from .compact import write_csv
from .inference import group_sum,holm

FIELDS=['y4','cib4','matched']


def measure(tag,z):
    n,ids,bands,_=s.model_data(z,0)
    for j,(width,offset) in enumerate(s.a.GEO):
        geo=s.a.merge_blocks(ids,width,offset)
        g=len(np.unique(geo))
        seed=sign.SEED+100*s.r.cx.TAGS.index(tag)+j
        neg=sign.subsets(g,seed)
        for filt,w in s.al.FILTERS.items():
            for field in FIELDS:
                base=dict(survey=tag,width=width,offset=offset,groups=g,n=n.sum(),
                        seed=seed,exact=g<=16,filter=filt,field=field)
                x=np.einsum('gcij,c->gij',bands[:,:,s.ALL.index(field)],w)
                raw=group_sum(x,geo)
                coef=sign.coefficients(raw)
                np.testing.assert_allclose(coef[:,0],(raw*s.al.TRACE).sum(axis=(1,2)),atol=1.e-11)
                checks=sign.test(coef,neg,check=True)
                for test in ['all','trace']:
                    yield 'sign',dict(**base,test=test,p=checks[test],draws=len(neg),
                         tolerance=checks['tolerance'],zero_margin=checks['zero_margin'] if test=='all' else np.nan,
                         grid=checks['grid'] if test=='all' else np.nan,
                         angle=np.rad2deg(checks['theta']) if test=='all' else np.nan)
                if width!=6:
                    continue
                a=np.arange(181)
                t=np.deg2rad(a)
                scores=sign.evaluate(coef,t)
                delta=-(neg@coef)
                steps=sum((sign.evaluate(delta[k:k+4096],t)>=-checks['tolerance']).sum(axis=0)
                            for k in range(0,len(neg),4096))
                mean=scores.sum(axis=0)/n.sum()
                se=s.grouped((scores-n[:,None]*mean)/n.sum())
                if (steps/len(neg)>checks['all']).any():
                    raise ArithmeticError('sampled angle')
                for angle,v,u,b in zip(a,mean,se,steps):
                    yield 'circle',dict(**base,angle=angle,value=v,se=u,p=b/len(neg))


def run():
    out={'sign':[],'circle':[]}
    for tag in s.r.cx.TAGS:
        z=s.s.collect(tag,read_only=True)
        for key,row in measure(tag,z):
            out[key].append(row)
    frame=pd.DataFrame(out['sign'])
    for use,n in [(frame.field.isin(s.Y),8),(frame.field.eq('matched'),4)]:
        parts=frame[use].groupby(['filter','width','offset'])
        if (parts.size()!=n).any() or len(parts)!=2*len(s.a.GEO):
            raise ValueError('sign family')
        frame.loc[use,'adjusted']=parts.p.transform(holm)
    print(frame[(frame.width==6)&frame['filter'].eq('edge')][
         ['survey','field','test','groups','p','adjusted','angle']].to_string(index=False))
    write_csv(s.s.c.OUT/'moving_sign.csv',frame)
    write_csv(s.s.c.OUT/'moving_circle.csv',pd.DataFrame(out['circle']))


if __name__=='__main__':
    run()
