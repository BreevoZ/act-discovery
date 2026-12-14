"""Z41. New mask displacements, conditional intervals and calibration."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK,legend
from .coverage_figures import stamp,horizontal,cross


def sweep():
    t=read('sweep_profile').query(
        "area=='west' and field=='clean' and design=='local' and part=='residual'")
    d=read('sweep_design').query(
        "area=='west' and field=='clean' and design=='local' and part=='residual'")
    fig=plt.figure(figsize=(11.65,6.47))
    grid=fig.add_gridspec(2,2,left=.089,right=.986,bottom=.102,top=.865,hspace=.59,wspace=.235)
    a=fig.add_subplot(grid[0,:])
    b=fig.add_subplot(grid[1,0])
    c=fig.add_subplot(grid[1,1])
    styles=[('Six earlier shifts',INK,'D'),('New, nearer shifts',BLUE,'o'),
            ('New, farther shifts',TEAL,'s')]
    legend(fig,styles)
    for j,p in enumerate([a,b,c]):
        cross(p,False)
        p.set_title(['a   Western ACT residual across translated mask positions',
                'b   Average by distance from earlier positions',
                'c   Fine scan around the true position'][j],loc='left',pad=9)
    for sign in [-1,1]:
        q=t[sign*t.arcmin>60].sort_values('arcmin')
        alpha=q.arcmin.values/60.
        dist=np.min(abs(abs(q.arcmin.values[:,None])-np.array([120,240,360])),axis=1)
        a.plot(alpha,q.value.values*1.e3,color=GREY,alpha=.5,lw=.85,zorder=-1)
        for k,take in enumerate([dist==0,(dist!=0)&(dist<30),dist>30]):
            label,col,marker=styles[k]
            a.scatter(alpha[take],q.value.values[take]*1.e3,s=38 if k==0 else 15,
                marker=marker,c=col,ec='white',lw=.55,zorder=3)
    a.axvspan(-1.,1.,lw=0,alpha=.085,color=GREY)
    a.text(0.,-.75,'Panel c',size=9.,ha='center',color=GREY)
    a.set(xlim=(-7.2,7.2),xticks=np.arange(-7,8),xlabel='Shift in right ascension   [degrees]')
    for value in [0]+list(range(3,60,6)):
        row=lookup(d,contrast='old' if not value else 'step_'+str(value))
        k=0 if not value else (1 if value<30 else 2)
        label,col,marker=styles[k]
        b.errorbar(value,row.value*1.e3,yerr=1.993*row.se*1.e3,c=col,fmt=marker,capsize=2.25,
                   lw=1.35,ms=6,mec='white',mew=.62)
    b.set(xlabel='Distance to nearest earlier shift   [arcmin]',xticks=[0,9,21,33,45,57])
    q=t[abs(t.arcmin)<=60].sort_values('arcmin')
    xx=q.arcmin.values
    y=q.value.values*1.e3
    dy=q.se.values*1.e3*1.993
    c.fill_between(xx,y-dy,y+dy,color=BLUE,alpha=.12,lw=0)
    c.plot(xx,y,color=BLUE,lw=1.35)
    c.axvline(0.,color=GREY,ls=':',lw=1.)
    c.set(xlim=(-60.,60.),xlabel='Shift about the true position   [arcmin]')
    for p in [a,b]:
        p.set_ylabel('Residual per thousand')
    save(fig,'sweep_displacements')


def conditional():
    a=read('sweep_conditional').query("width==6 and design=='local'")
    d=read('sweep_simulation').query("law=='normal'")
    fig,(p,q)=plt.subplots(1,2,figsize=(11.5,4.82),gridspec_kw={'width_ratios':[1.22,1.]})
    fig.subplots_adjust(left=.146,right=.978,top=.821,bottom=.163,wspace=.269)
    rows=[('native','Native maximum'),('coarse','Coarse maximum'),
          ('joint','Both maxima'),('joint_grid','Both and grid')]
    horizontal(p,['Unconditional']+[y[1] for y in rows])
    d0=a[a.contrast=='old_less_fresh']
    ref=d0.iloc[0]
    p.axvline(ref.observed*1.e3,ls='--',c=INK,lw=1.5,label='Observed')
    for j,(rule,_) in enumerate([('none','')]+rows):
        if j==0:
            low,median,high=-1.96*ref.sd,0.,1.96*ref.sd
        else:
            t=lookup(d0,rule=rule)
            low,median,high=t.low,t['median'],t.high
        p.errorbar(median*1000.,4-j,xerr=[[1000.*(median-low)],[1000.*(high-median)]],
             c=TEAL if j else GREY,fmt='o',ms=6.3,capsize=3,lw=1.7,mec='white',mew=.65)
    p.set_xlabel('Earlier minus farther shifts per thousand',labelpad=7)
    p.set_title('a   Null median and central 95% interval',loc='left',pad=12)
    p.legend(loc='lower right')
    styles=[('ordinary','Ordinary',RUST),('conditional','Conditional',TEAL)]
    xx=np.arange(4)
    for j,(method,label,col) in enumerate(styles):
        t=d[d.method==method]
        q.bar(xx+(j-.5)*.36,t.p05*100.,color=col,width=.34,label=label)
    q.axhline(5.,lw=1.,c=INK,ls='--')
    q.set_xticks(xx,['0 / 0','0 / .65','.4 / 0','.4 / .65'])
    q.set_xlabel('Common correlation / repeat correlation',labelpad=7)
    q.set_ylabel('Rejections at 5%   [%]')
    q.set_title('b   A search over 64 Gaussian candidates',loc='left',pad=12)
    q.legend(loc='upper right')
    save(fig,'sweep_selection')


if __name__=='__main__':
    sweep()
    conditional()
