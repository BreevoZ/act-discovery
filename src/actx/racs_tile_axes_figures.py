"""Z106. Alignment in two tile categories and across angular randomizations."""
import pandas as pd
from .completeness_figures import read,save,TEAL,RUST,BLUE,GREY,lookup
from .microwave_center_figures import canvas
from .radio_scatter_figures import style,intervals


def run():
    tbl=read('racs_tile_axes_main')
    arms=read('racs_tile_controls_arms')
    r=read('racs_tile_controls_random')
    fig,(a,b,c,d)=canvas()
    fig.subplots_adjust(left=.158,right=.966,top=.918,hspace=.61,wspace=.61,bottom=.088)
    for ax in [a,b,c,d]:
        ax.axvline(0.,color=GREY,lw=.75)
    for j,(key,lab) in enumerate([('same','Same'),('different','Across')]):
        col,mark=[(TEAL,'o'),(RUST,'s')][j]
        v=arms[(arms.term=='alignment')&(arms.group==key)]
        row=pd.Series(dict(value=v.iloc[0].value,low=v.low.min(),high=v.high.max()))
        intervals(a,row,col,4.15-.3*j,1.,mark)
        for k,mode in enumerate(['permutation','three','one','tile']):
            z=lookup(r,mode=mode,arm=key,term='alignment')
            intervals(a,z.rename(index={'value':'data','mean':'value'}),col,3.15-k-.3*j,1.,mark)
        a.plot([],[],c=col,marker=mark,ls='none',label=lab)
    style(a,['Observed','Sky shuffle','3° cells','1° cells','Tile shuffle'],'a   Directional coherence','Mean axial alignment')
    a.legend(loc='lower left',frameon=False,fontsize=8.6,handletextpad=.3)
    checks=[('main','Main'),('narrow','0.05° bins'),('bearing','Bearing'),('noise','Noise'),
            ('shape','Shape'),('close','0.2°–0.7°'),('far','0.7°–1.2°')]
    for k,(key,label) in enumerate(checks):
        row=lookup(tbl,case=key,sample='main',term='alignment')
        intervals(b,row,TEAL if k==0 else BLUE,len(checks)-1-k)
    style(b,[v for _,v in checks],'b   Matched contrast checks','Same less across')
    for k,(key,label) in enumerate([('eight','8–10'),('main','10–15'),('moderate','15–30'),
                                     ('bright','30–100'),('strong','100–300')]):
        row=lookup(tbl,case='main',sample=key,term='alignment')
        intervals(c,row,TEAL if k==1 else BLUE,4-k)
    style(c,['8–10','10–15','15–30','30–100','100–300'],'c   Integrated flux in mJy','Same less across')
    region=read('racs_tile_axes_grid')
    z=region[region.term=='alignment']
    names=[]
    for h,(_,row) in enumerate(z.iterrows()):
        tag='Tiles' if row.kind=='tile' else f'{row.width:.0f}°  +{row.phase:.0f}°'
        names.append(tag)
        intervals(d,row,RUST if row.kind=='tile' else BLUE,len(z)-h-1)
    style(d,names,'d   Region deletions','Same less across')
    save(fig,'racs_tile_axes')


if __name__=='__main__':
    run()
