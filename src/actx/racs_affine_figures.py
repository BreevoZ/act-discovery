"""Z116. Distinguish missing-case bounds, response terms and held-out scores."""
from .microwave_center_figures import canvas
from .racs_peak_figures import point,finish,AREAS
from .completeness_figures import read,save,lookup,INK


def panel(ax,t,rows,title,label,limits,threshold=None):
    for j,(name,area,col,mark) in enumerate(AREAS):
        for i,(_,where) in enumerate(rows):
            r=lookup(t,area=area,**where)
            point(ax,len(rows)-.85-i-.3*j,r,col,mark,name if i==0 else None)
    finish(ax,[tag for tag,_ in rows],title)
    ax.set(xlim=limits,xlabel=label)
    if threshold is not None:
        ax.axvline(threshold,ymax=.85,ls='--',lw=1.1,c=INK)


def run():
    main=read('racs_affine_main')
    fitted=read('racs_affine_cv_main')
    cal=read('racs_affine_calibration')
    ref=lookup(read('racs_affine_sensitivity'),area='north',case='main',rho=80).bound
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(12.,8.)
    fig.subplots_adjust(left=.14,right=.975,hspace=.51,wspace=.62)
    label='Gain derivative   [10⁻³ nat]'
    panel(a,main,[
       ('Worst case',dict(case='main',term='lower')),('Best case',dict(case='main',term='upper')),
       ('Single fit',dict(case='main',term='matched')),('All nearest',dict(case='component',term='matched'))],
       'a   Including ambiguous low1 matches',label,(-19.,25.),ref)
    panel(b,main,[
       ('Forecast term',dict(case='main',term='forecast')),('ACT term',dict(case='main',term='event')),
       ('Displaced term',dict(case='displaced',term='event')),('ACT sum',dict(case='main',term='matched')),
       ('Displaced sum',dict(case='displaced',term='matched'))],
       'b   What sets the fixed derivative?',label,(-8.,9.))
    panel(c,cal,[(tag,dict(case=k,target=t,term='gain')) for tag,k,t in [
        ('ACT fixed','fixed','center'),('Recenter','intercept','center'),
        ('+ slope','slope','center'),('Offset fixed','fixed','control'),
        ('Recenter','intercept','control'),('+ slope','slope','control')]],
        'c   Separately calibrated predictions',label,(-1.5,8.))
    panel(d,fitted,[(tag,dict(case=k,term=term,score='log')) for tag,k,term in [
       ('PP over TT','main','peak'),('K over TT','main','color'),('1.5 over PP','main','excess'),
       ('Offset PP','offset','peak'),('Offset K','offset','color')]],
       'd   Full refits on usable matches','Test loss decrease   [10⁻³ nat per source]',(-6.8,15.5))
    save(fig,'racs_affine')


if __name__=='__main__':
    run()
