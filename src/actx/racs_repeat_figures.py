"""Z109. Four views of repeatable 887.5 MHz directions."""
from .microwave_center_figures import canvas
from .completeness_figures import read,save,TEAL,RUST,BLUE,INK,GREY,lookup


def run():
    fig,(one,two,three,four)=canvas()
    fig.subplots_adjust(left=.14,right=.969,hspace=.52,wspace=.56)
    rows=read('racs_repeat_main')
    shape=read('racs_repeat_geometry')
    trials=read('racs_repeat_exchange')
    groups=[(1,'flat'),(1,'steep'),(0,'flat'),(0,'steep')]
    names=['Flag 1   flat','Flag 1   steep','Flag 0   flat','Flag 0   steep']
    for ax in (one,two,three,four):
        ax.axvline(0.,c=GREY,lw=.8,ymax=.84)
        ax.axhspan(-.5,1.5,fc='#eef3f6',ec='none',zorder=-2)
        ax.set_yticks([3,2,1,0],names)
        ax.tick_params(axis='y',length=0,pad=6)
        ax.spines['left'].set_visible(False)
        ax.set_ylim(-.55,4.13)
    for k,(flag,band) in enumerate(groups):
        y=3-k
        sel=dict(flag=flag,band=band,structure='both')
        w=lookup(shape,**sel)
        one.plot([w.mark2,w.raw_beam],[y,y],lw=1.5,c='#c9d6dc',zorder=-1)
        for val,mark,color,name in [(w.raw_beam,'s',RUST,'Fitted'),
                                     (w.mark2,'o',TEAL,'Beam removed')]:
            one.plot(val,y,marker=mark,ms=6,c=color,label=name if k==0 else None)
        for ax,tag,lab,col,mark,dy in [
              (two,'same','Same source',BLUE,'o',.14),(two,'near','Neighbor',GREY,'s',-.14),
              (three,'excess','Corrected',TEAL,'o',.14),(three,'observed','Fitted',RUST,'s',-.14)]:
            r=lookup(rows,**sel,term=tag)
            ax.errorbar(r.value,y+dy,xerr=[[r.value-r.low],[r.high-r.value]],fmt=mark,
                        color=col,capsize=2.8,ms=5.2,label=lab if k==0 else None)
        r=lookup(trials,**sel,mode='main',term='excess')
        four.plot([r.low,r.high],[y,y],lw=6,solid_capstyle='butt',c='#b9c9d1',
                  label='Swapped 95%' if k==0 else None)
        four.plot(r.value,y,marker='o',c=TEAL,ms=6,label='Measured' if k==0 else None)
        four.annotate(f'{r.pairs:,}',(r.value,y),xytext=(7,-3.5),textcoords='offset points',
                      color=INK,fontsize=9.2)
    for ax,title,label,limits in [
         (one,'a   Low2 alignment with its own beam','Mean cosine of twice the angle difference',(-.23,1.01)),
         (two,'b   Cross-epoch direction agreement','Alignment on the same pair support',(-.15,.43)),
         (three,'c   Same source minus neighbor','Excess alignment',(-.07,.43)),
         (four,'d   Each source used only once','Excess alignment and number of pairs',(-.105,.47))]:
        ax.set(xlabel=label,xlim=limits)
        ax.set_title(title,loc='left',pad=8)
        ax.legend(loc='upper center',ncol=2,handlelength=1.4,columnspacing=1.3,
                  fontsize=9.4,handletextpad=.45,borderaxespad=.2)
    save(fig,'racs_repeat_axes')


if __name__=='__main__':
    run()
