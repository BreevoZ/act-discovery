"""Exploratory reduced models. Include geographic variation of the trained slopes."""
from . import microwave_exterior_check as c


def run():
    tags=c.p.q.rp.TAGS
    d={tag:c.x.select(c.e.collect(tag)) for tag in tags}
    out=[]
    for i,tag in enumerate(tags):
        for model in ['difference_T','difference','no_triple']:
            co=c.l.transfer(d[tags[1-i]],d[tag],construct=lambda v:c.design(v,model))
            out.append(dict(tag=tag,model=model,bits=co['mean'][0],se=co['error'][0],
                   fixed=co['conditional'][0],low=co['loo'][:,0].min(),high=co['loo'][:,0].max()))
    c.p.a.h.write('exterior_reduced',out)


if __name__=='__main__':
    run()
