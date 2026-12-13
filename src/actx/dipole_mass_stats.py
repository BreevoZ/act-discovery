"""Z4b. Common-mask estimates and control stacks for the released convergence maps."""
import numpy as np
import pandas as pd
from . import dipole_regions as r, dipole_mass as m
from .compact import write_csv

OUT=r.g.OUT


def analysis(obs):
    results=[]
    for (sample,window),d in obs.groupby(['sample','window']):
        primary=sample=='act' and window=='nominal'
        maps=(m.JOINT if sample=='joint' else m.MAIN if primary else m.PRIMARY)+m.BOTH
        geo=(m.PRIMARY if sample=='act' else m.JOINT)+['B']
        fields=maps.copy()
        if window=='nominal':
            d=d.copy()
            for k in maps:
                d[k+'_center']=d[k]+d[k+'_ctrl']
                fields+=[k+'_center',k+'_ctrl']
            if sample=='joint':
                d['pr4_minus_act']=d['pr4_long']-d['mv_long']
                fields+=['pr4_minus_act']
                geo=geo+['pr4_minus_act']
        if not np.isfinite(d[fields].values).all():
            raise ValueError('missing map statistics')
        res=pd.DataFrame(r.analyze(d,fields,geo,matched=primary))
        if primary:
            r.adjust(res,'positive_kappa',['mv_low','pol_low'],side='one')
            r.adjust(res,'reconstruction_null',['curl_low','diff_low'])
        results.append(res.assign(sample=sample,window=window))
    return pd.concat(results,ignore_index=True)


def main():
    obs,_=m.collect()
    table=analysis(obs)
    main=obs[(obs['sample']=='act')&(obs.window=='nominal')&(obs.part=='all')]
    write_csv(OUT/'dipole_mass_regions.csv',main.dropna(axis=1,how='all'))
    write_csv(OUT/'dipole_mass.csv',table)
    sub=table[table.family.notna()]
    print(sub[['survey','part','n','field','regions','value','se','t','holm']].to_string(index=False))


if __name__=='__main__':
    main()
