"""V. Diagnostic figures of thermal, projected lensing and tracer order statistics."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.stats import chi2
from .figures import RESULTS,BLUE,TEAL,RUST,GREY,INK,SKY,save

NAMES={'main':'Photo  0.70–1.10','early_spec':'Spec  0.40–0.70',
       'early_photo':'Photo  0.40–0.70,  M < 1','late_photo':'Photo  1.10–1.35'}
ORDER=[('M',BLUE,'Order by $m$'),('M_at_B',RUST,'Order by $m$, balance $B$'),
       ('B_at_M',TEAL,'Order by $B$, balance $m$')]


def read(name):
    return pd.read_csv(RESULTS/(name+'.csv'))


def cross(ax,vertical=True):
    if vertical:
        ax.axvline(0,color=GREY,lw=.95,zorder=-4)
        ax.grid(axis='x',alpha=.1)
    else:
        ax.axhline(0,color=GREY,lw=.95,zorder=-4)
        ax.grid(axis='y',alpha=.1)


def mark(ax,x,s,y,color,m='o',scale=1.,open_=False):
    ax.errorbar(x*scale,y,xerr=s*scale,fmt=m,c=color,capsize=2.5,ms=5,lw=1.35,
                mfc='white' if open_ else color)


def contrasts():
    fig,axes=plt.subplots(1,2,figsize=(9.1,5.75),sharey=True,layout='constrained')
    a=read('matched_primary').set_index('cohort')
    b=read('matched_checks').query('cohort=="main"').set_index('variant')
    c=read('balance_primary').query('cohort=="main"').iloc[0]
    rows=[]
    def entry(v,name,color,gap=0.,shape='o'):
        y=0. if len(rows)==0 else rows[-1][0]-1.-gap
        rows.append((y,name,v,color,shape))
    for j,(key,name) in enumerate(NAMES.items()):
        entry(a.loc[key],name,BLUE if not j else GREY,shape='D' if not j else 'o')
    for i,(key,name) in enumerate([('omit_N','Allow different counts'),('N6_7','N = 6–7'),
                                  ('N8_10','N = 8–10'),('N11_15','N = 11–15'),
                                  ('lower_mass','M < 1'),('higher_mass','M ≥ 1'),
                                  ('narrow_z','Redshift bins of 0.01'),('clean17','Source cut at 17′')]):
        entry(b.loc[key],name,INK,.75 if i==0 else 0.,'s' if i==0 else 'o')
    for key,color,title,gap in [('M',RUST,'Order by m, balance B',.75),
                                ('B',TEAL,'Order by B, balance m',0.)]:
        row={f+s:c[f+'_'+key+s] for f in ['y','k'] for s in ['','_se']}
        entry(row,title,color,gap,'D')
    for ax,(u,h,s,label) in zip(axes,[('y','a   Compensated pressure',1.,r'$10^6\,\Delta y_{\rm core}$'),
                                     ('k','b   Long-band convergence',1000.,r'$10^3\,\Delta\kappa_{\rm long}$')]):
        cross(ax)
        for j,(y,name,v,color,m) in enumerate(rows):
            if j in (4,12):
                ax.axhline(y+.875,lw=.6,alpha=.35,color=GREY)
            if j==0:
                ax.axhspan(-.42,.42,color=BLUE,alpha=.075,lw=0)
            mark(ax,v[u],v[u+'_se'],y,color,m,s)
        ax.set(yticks=[p[0] for p in rows],yticklabels=[p[1] for p in rows],xlabel=label,
               ylim=(rows[-1][0]-.65,.7))
        ax.tick_params(axis='y',length=0,pad=6)
        ax.spines['left'].set_visible(False)
        ax.set_title(h,loc='left',pad=10)
    axes[0].set(xlim=(-.01,.157),xticks=[0.,.04,.08,.12])
    axes[1].set(xlim=(-2.,1.05),xticks=[-2.,-1.5,-1.,-.5,0.,.5,1.])
    save(fig,'rank_contrasts')


def ellipse(ax,x,y,V,color,name):
    u,p=np.linalg.eigh(V)
    a=np.degrees(np.arctan2(p[1,1],p[0,1]))
    for q in [.95,.68]:
        h,w=2.*np.sqrt(u*chi2.ppf(q,2))
        ax.add_patch(Ellipse((x,y),w,h,angle=a,edgecolor=color,
                             facecolor=color,alpha=.095 if q>.9 else .16,lw=.6))
        if q>.9:
            ax.add_patch(Ellipse((x,y),w,h,angle=a,edgecolor=color,
                                 fill=False,lw=1.2))
    ax.scatter(x,y,marker='o',s=21,color=color,label=name,zorder=5)


def balance():
    b=read('matched_checks').query('cohort=="main"').set_index('variant')
    c=read('balance_primary').query('cohort=="main"').iloc[0]
    v=read('balance_cov').query('cohort=="main"').set_index('quantity')
    flow=read('circulation_summary').query('cohort=="main"').set_index('version')
    fig,axes=plt.subplots(1,2,figsize=(10.1,4.45),layout='constrained',
                          gridspec_kw={'width_ratios':[1.19,1.]})
    ax=axes[0]
    cross(ax)
    cross(ax,False)
    for key,color,label in [('omit_N',GREY,'Different counts allowed'),('main',BLUE,'Identical counts')]:
        r=b.loc[key]
        p=r['corr']*r.y_se*r.k_se*1000.
        ellipse(ax,r.y,r.k*1000.,[[r.y_se**2,p],[p,(1000.*r.k_se)**2]],color,label)
    for x,color,label in [('M',RUST,'Balance $B$'),('B',TEAL,'Order by $B$, balance $m$')]:
        names=['y_'+x,'k_'+x]
        V=v.loc[names,names].values*np.array([[1.,1000.],[1000.,1.e6]])
        ellipse(ax,c[names[0]],1000.*c[names[1]],V,color,label)
    ax.set_title('a   Joint uncertainty in the main sample',loc='left')
    ax.legend(loc='lower right',borderaxespad=.3,handletextpad=.3,fontsize=8.3)
    ax.set(xlabel=r'$10^6\,\Delta y_{\rm core}$',ylabel=r'$10^3\,\Delta\kappa_{\rm long}$',
           ylim=(-2.12,1.35),xlim=(-.018,.166),xticks=[0,.04,.08,.12,.16])
    ax=axes[1]
    cross(ax)
    entries=[(None,'Spline'),('all','All'),('count','By N'),('count_source','N and imaging'),
             ('count_source_z','Also by Δz = 0.1'),('count_source_fine','Also by Δz = 0.02')]
    for j,(key,name) in enumerate(entries):
        info=c if key is None else flow.loc[key]
        for r,color,marker,off in [('M',RUST,'o',.14),('B',TEAL,'s',-.14)]:
            mark(ax,info['k_'+r],info['k_'+r+'_se'],-j+off,color,marker,1000.)
    ax.set(yticks=-np.arange(len(entries)),yticklabels=[s for k,s in entries],ylim=(-5.55,.55),
           xlim=(-1.88,1.22),xlabel=r'$10^3\,\Delta\kappa_{\rm long}$')
    ax.axhspan(-.42,.42,lw=0,color=GREY,alpha=.1)
    ax.set_title('b   Exact histogram balance',loc='left')
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y',length=0,pad=4)
    save(fig,'rank_balance')


def scales():
    a=read('scale_profiles').query('cohort=="main"')
    fig,axes=plt.subplots(1,3,figsize=(11.,3.95))
    fig.subplots_adjust(left=.075,bottom=.24,right=.99,wspace=.32,top=.89)
    for ax,(f,w,h,scale,limit,label) in zip(axes,[
          ('cib4','ann','a   Native pressure',1.,17.,r'$10^6\,\Delta y$'),
          ('baseline','long','b   Long-band lensing',1.e3,80.,r'$10^3\,\Delta\kappa$'),
          ('baseline','full','c   Lensing to $L=2300$',1.e3,80.,r'$10^3\,\Delta\kappa$')]):
        cross(ax,False)
        for j,(key,color,name) in enumerate(ORDER):
            t=a[(a.field==f)&(a.window==w)&(a.ordering==key)&(a.outer<=limit)]
            center=(t.inner+t.outer)*.5+(j-1)*.16*(t.outer-t.inner)
            ax.errorbar(center,t.value*scale,t.se*scale,label=name,marker=['o','s','D'][j],c=color,
                        ms=4.2,lw=1.15,ls=['-',':','--'][j],capsize=2)
        ax.set(xlim=(0,limit),xlabel='Radius  [arcmin]',ylabel=label,
               xticks=np.arange(0,limit+.01,4 if limit<20 else 20))
        ax.set_title(h,loc='left')
    fig.legend(*axes[0].get_legend_handles_labels(),ncol=3,loc='lower center',bbox_to_anchor=(.52,.012))
    save(fig,'rank_scales')



def tracers():
    """Color encodes the t statistic and text gives percent of weighted random reference."""
    a=read('trace_fields').query('ordering=="M_at_B"')
    fig,axes=plt.subplots(1,2,figsize=(10.75,4.2),layout='constrained',sharey=True)
    rings=['inner','outer','first','second','far']
    bands=['central','wings','adjacent','side','tail','remote']
    ticks=['0–5','5–10','10–25','25–50','50–80','≥80']
    for j,(ax,cohort,title) in enumerate(zip(axes,['photo','spec'],['a   Photo with DESI central','b   WH24 spectroscopy'])):
        b=a[a.cohort==cohort].set_index('field')
        g=np.array([[r+'_'+v for v in bands] for r in rings])
        h=b.loc[g.ravel()]
        t=(h.estimate/h.se).values.reshape(g.shape)
        percent=100.*(h.estimate.values/b.loc[(g+'_back').ravel()].average.values).reshape(g.shape)
        im=ax.imshow(t,vmin=-8.,vmax=8.,cmap=SKY,aspect='auto',interpolation='nearest')
        for r,v in np.ndindex(g.shape):
            y=percent[r,v]
            label=f'{y:+.1f}' if abs(y)<100 else f'{y:+.0f}'
            if abs(y)<.05:
                label='0.0'
            ax.text(v,r,label.replace('-','−'),ha='center',va='center',fontsize=10,
                    color='white' if abs(t[r,v])>=4.1 else INK)
        ax.set(xticks=np.arange(len(bands)),xticklabels=ticks,yticks=np.arange(len(rings)),
               yticklabels=['0.2–3','3–8','8–15','15–30','30–60'],
               xlabel=r'Normalized redshift separation  [$10^{-3}$]')
        ax.spines[['left','bottom']].set_visible(False)
        ax.tick_params(axis='both',length=0,pad=6)
        for k in range(5):
            ax.axvline(k+.5,c='white',lw=1.)
            if k<4:
                ax.axhline(k+.5,c='white',lw=1.)
        ax.set_title(title,loc='left',pad=8)
        if not j:
            ax.set_ylabel('Radius  [arcmin]')
    bar=fig.colorbar(im,ax=axes,orientation='horizontal',aspect=57,shrink=.80,pad=.05,extend='both')
    bar.set_label('Color gives the geographic t statistic. Cell values are contrasts in % of the random reference.')
    save(fig,'rank_tracers')


def tomography():
    a=read('tomo_primary').query('ordering=="M_at_B" and area=="test"').set_index('cohort')
    p=read('tomo_parts').query('ordering=="M_at_B" and area=="both_ref" and model=="base"'
                               ' and base=="ref" and band=="long"')
    fig,axes=plt.subplots(1,3,figsize=(11.9,3.85),layout='constrained',
                          gridspec_kw={'width_ratios':[1.25,1.05,1.]})
    for ax,title in zip(axes,['a   ACT overlap','b   Forecast by angle','c   Forecast by redshift']):
        cross(ax)
        ax.set_title(title,loc='left',pad=10)
        ax.tick_params(axis='y',length=0,pad=4)
        ax.spines['left'].set_visible(False)
    ax=axes[0]
    for j,(cohort,color) in enumerate([('photo',BLUE),('spec',RUST)]):
        y=a.loc[cohort]
        for k,(q,m) in enumerate([('actual','o'),('pred','s'),('remaining','D')]):
            mark(ax,y[q],y[q+'_se'],-k-3.8*j,color,m,1000.,open_=k==2)
    ax.axhline(-2.9,c=GREY,lw=.6,alpha=.4)
    ax.set(yticks=[0,-1,-2,-3.8,-4.8,-5.8],
           yticklabels=['Photo · ACT','Predicted','Residual','Spec · ACT','Predicted','Residual'],
           xlim=(-3.9,1.45),ylim=(-6.45,.65),xlabel=r'$10^3\,\Delta\kappa_{\rm long}$')
    for ax,terms,labels,ylabel in [
          (axes[1],['center','inner','outer','field','far','beyond'],
           ['<0.2′','0.2–3′','3–8′','8–30′','30–60′','>60′'],''),
          (axes[2],['near','separated','tail','remote','beyond'],
           ['<0.01','0.01–0.05','0.05–0.08','≥0.08','>60′'],'')]:
        for j,(key,color,name) in enumerate([('photo',BLUE,'Photo'),('spec',RUST,'Spec')]):
            y=p[p.cohort==key].set_index('quantity')
            for k,term in enumerate(terms):
                r=y.loc[term]
                mark(ax,r.value,r.se,-k+.14-.28*j,color,['o','s'][j],1000.)
            np.testing.assert_allclose(y.loc[terms].value.sum(),y.loc['predicted'].value,atol=1.e-13)
        ax.set(yticks=-np.arange(len(terms)),yticklabels=labels,xlim=(-1.05,.35),xticks=[-1.,-.75,-.5,-.25,0.,.25],
               ylim=(.45-len(terms),.55),ylabel=ylabel,xlabel=r'Contribution to $10^3\,\Delta\widehat\kappa$')
        ax.axhline(-len(terms)+1.5,lw=.6,color=GREY,alpha=.4)
    save(fig,'rank_forecast')


def direction():
    a=read('zframe_checks')
    b=read('zframe_ratio')
    labels=['Planned test','Positive offset','Negative offset','Equal sign weights',
            'Offset below 0.005','Spec placebo','Common z range','Origin at WH24']
    variants=['main','e_positive','e_negative','equal','tiny','spec','edge_spec','edge_wh']
    fig,axes=plt.subplots(1,2,sharey=True,figsize=(9.6,4.15),layout='constrained')
    for ax,title,key in zip(axes,['a   3–8 arcmin','b   8–30 arcmin'],['outer','field']):
        cross(ax)
        y=a[a.ring==key].set_index('variant')
        for j,v in enumerate(variants):
            k=b[(b.ring==key)&(b.method=='equal')].iloc[0] if v=='equal' else y.loc[v]
            mark(ax,k.odd,k.odd_se,-j,BLUE if j<4 else GREY,'o',100.)
            if v!='equal':
                mark(ax,k.back_odd,k.back_odd_se,-j-.23,RUST,'s',100.,open_=True)
        ax.set(yticks=-np.arange(len(labels)),yticklabels=labels,ylim=(-7.7,.52),
               xlabel='Oriented density difference  [%]')
        ax.tick_params(axis='y',length=0,pad=5)
        ax.axhline(-3.6,lw=.6,alpha=.45,c=GREY)
        ax.axhline(-5.6,lw=.6,alpha=.45,c=GREY)
        ax.axhspan(-.45,.35,lw=0,color=BLUE,alpha=.08)
        ax.spines['left'].set_visible(False)
        ax.set_title(title,loc='left',pad=8)
    save(fig,'rank_direction')


if __name__=='__main__':
    contrasts()
    balance()
    scales()
    tracers()
    tomography()
    direction()
