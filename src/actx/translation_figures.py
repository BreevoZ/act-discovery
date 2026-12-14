"""Z39. Crossed source masks, locality and geographic sensitivity."""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from .completeness_figures import read,save,lookup,BLUE,TEAL,RUST,GREY,INK,legend
from .coverage_figures import stamp,horizontal,cross
from .figures import SKY


def matrix():
    d=read('translation_matrix').query("area=='full' and design=='local'")
    fig,axes=plt.subplots(1,2,figsize=(10.75,6.27))
    fig.subplots_adjust(left=.076,right=.982,top=.919,bottom=.243,wspace=.175)
    for j,(ax,k,label) in enumerate(zip(axes,['matched','other'],
                            ['a   Compatible ACT detections','b   Incompatible ACT detections'])):
        t=d[d.field==k].pivot(index='gate',columns='tag',values='value')
        m=t.values*1000.
        image=ax.imshow(m,interpolation='none',vmin=-2.,vmax=2.,cmap=SKY)
        for (u,v),x in np.ndenumerate(m):
            c='white' if abs(x)>.97 else INK
            if u==v:
                ax.add_patch(Rectangle((v-.475,u-.475),.95,.95,fc='none',ec=INK,lw=1.24))
            ax.text(v,u,f'{x:.2f}'.replace('-','−'),va='center',ha='center',color=c,
                    size=8.6,fontweight='bold' if u==v else 'normal')
        ax.set_xticks(np.arange(len(t)),t.columns)
        ax.set_yticks(np.arange(len(t)),t.index)
        ax.tick_params(length=0,pad=5)
        for k0 in [2.5,3.5]:
            ax.axhline(k0,lw=.7,color=INK,ls=':')
            ax.axvline(k0,lw=.7,color=INK,ls=':')
        ax.set_title(label,loc='left',pad=12)
        ax.set_xlabel('Shift used to tag detections   [°]',labelpad=5)
        if not j:
            ax.set_ylabel('Shift used to select anchors   [°]',labelpad=5)
        ax.spines[['bottom','left']].set_visible(False)
    c=fig.add_axes([.226,.099,.60,.022])
    cb=fig.colorbar(image,cax=c,orientation='horizontal')
    cb.set_label('Change in tagged response within strata   [signed counts per thousand]',labelpad=5)
    save(fig,'translation_matrix')


def shifts():
    d=read('translation_effects').query("design=='local' and projection=='coupling'")
    styles=[('zero','Original',INK,'D'),('moved','Mean displaced',TEAL,'o'),
            ('extra','Original minus displaced',RUST,'s')]
    fig,(a,b)=plt.subplots(1,2,figsize=(11.7,5.6),gridspec_kw={'width_ratios':[1.,.87]})
    fig.subplots_adjust(left=.177,right=.973,top=.825,bottom=.139,wspace=.27)
    legend(fig,[x[1:] for x in styles])
    rows=[('full','matched','near_minus_far','ACT compatible'),('full','matched','near','Near pairs'),
          ('full','matched','far','Far pairs'),('full','clean','near_minus_far','ACT clean'),
          ('full','other','near_minus_far','ACT incompatible'),('west','matched','near_minus_far','ACT west'),
          ('west','xmatch','near_minus_far','eRASS1 west')]
    horizontal(a,[r[-1] for r in rows])
    cross(a)
    for y,(area,field,window,label) in enumerate(rows[::-1]):
        for i,(kind,_,col,mark) in enumerate(styles):
            r=lookup(d,field=field,window=window,area=area,effect=kind)
            stamp(a,r.value*1000,y+(1-i)*.24,r.se*1000,171 if area=='full' else 73,col,mark)
    a.axhline(1.5,color=GREY,lw=.75,alpha=.6)
    a.set_title('a   Same-mask interaction',loc='left',pad=12)
    a.set_xlabel('Signed counts per thousand',labelpad=6)
    t=read('translation_primary').query("projection=='coupling' and field=='matched'")
    lab=[]
    for i,(kind,_,col,mark) in enumerate(styles[1:]):
        p=t[t.effect==kind]
        lab=[str(int(w))+('*' if o else '') for w,o in zip(p.width,p.offset)]
        for j,r in enumerate(p.itertuples()):
            stamp(b,r.value*1000.,len(p)-1-j+(.5-i)*.28,r.se*1000.,r.groups,col,mark)
    horizontal(b,lab)
    cross(b)
    b.set_title('b   ACT compatible by region size',loc='left',pad=12)
    b.set_ylabel('Width in degrees     * shifted grid')
    b.set_xlabel('Signed counts per thousand',labelpad=6)
    save(fig,'translation_shifts')


if __name__=='__main__':
    matrix()
    shifts()
