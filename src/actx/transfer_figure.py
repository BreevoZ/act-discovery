"""Depth diagnostic with quantification of the total probability reassigned."""
import matplotlib.pyplot as plt
from .completeness_figures import read,lookup,legend,whisker,styling,save,BLUE,RUST,GREY


def main():
    data=read('transfer_effects').query("scale=='gain' and width==6")
    amount=read('transfer_support').query("field=='gain'")
    fig,axes=plt.subplots(1,3,figsize=(10.6,4.25))
    fig.subplots_adjust(left=.138,right=.984,bottom=.165,top=.79,wspace=.21)
    markers=[('One tile',RUST,'o'),('At least three tiles',BLUE,'s')]
    legend(fig,markers,top=.985)
    ticks=[4.2,3.,1.2,0.]
    names=['ACT   ELG','ACT   LRG','Planck   ELG','Planck   LRG']
    for y,foot,tag in zip(ticks,['act','act','external','external'],['elg','lrg']*2):
        field='mv_low' if foot=='act' else 'MV_low'
        keys=dict(footprint=foot,tag=tag)
        for dy,arm,(_,c,marker) in zip([.2,-.2],['A','B'],markers):
            whisker(axes[0],y+dy,lookup(amount,arm=arm,**keys),c,marker,100.)
            for k,prefix in enumerate(['raw_','ratio_'],start=1):
                row=lookup(data,field=field,term=prefix+arm,**keys)
                whisker(axes[k],y+dy,row,c,marker,1000.)
    titles=['a   Weight moved','b   Lensing change','c   Per unit moved']
    labels=[r'$Q$   [%]',r'$10^3\,\Delta_C$',r'$10^3\,\Delta_C\,/\,Q$']
    for k,ax in enumerate(axes):
        styling(ax,ticks,names if not k else ['']*4,labels[k],titles[k])
        ax.axhline(2.1,color=GREY,lw=.8,alpha=.25)
    axes[0].set_xlim(-.6,24.)
    axes[1].set_xlim(-.8,2.3)
    axes[2].set_xlim(-7.4,11.6)
    save(fig,'completeness_depth')


if __name__=='__main__':
    main()
