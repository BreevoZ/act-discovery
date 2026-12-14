"""Z125. What can native samples exclude after allowing for the final rounding?"""
import numpy as np
from .act_filter_figures import canvas,read,save,lookup,BLUE,TEAL,GREY,RUST,INK,AREAS
from . import act_filter_precision_kernel as k


def response(center,ell,order):
    m=255
    s2=k.envelope(ell)/k.GRID
    x=2.*np.cos((order-center)*np.pi/43200.)**2/s2-1.
    y=np.empty_like(x)
    far=x>1.
    def logcosh(x):
        return np.logaddexp(-x,x)-np.log(2.)
    y[far]=logcosh(m*np.arccosh(x[far]))
    y[~far]=np.log(np.maximum(1.e-20,abs(np.cos(m*np.arccos(np.clip(x[~far],-1.,1.))))))
    return (y-logcosh(m*np.arccosh(2./s2-1.)))/np.log(10.)


def run():
    fig,(a,b,c,d)=canvas()
    fig.set_size_inches(11.9,7.5)
    fig.subplots_adjust(left=.115,right=.978,wspace=.39,hspace=.54)
    known=read('act_filter_precision_rounds')
    moving=read('act_filter_precision_wide')
    native=read('act_filter_precision_local')
    x=np.linspace(0,21600,5001)
    a.axvspan(0.,4000.,color=GREY,alpha=.15)
    a.text(2000.,-5.4,'Allowed\nband',color=INK,ha='center',size=9)
    for center,edge,col,ls,name in [(21600,4000,BLUE,'-','Near Nyquist'),
                                    (5400,20200,RUST,'--','At 5,400')]:
        a.plot(x,np.maximum(-15.,response(center,edge,x)),ls=ls,lw=1.8,c=col,label=name)
    a.set_title('a   Frequency response of the two tests',loc='left',pad=10)
    a.set(ylim=(-15.8,1.),xlim=(0,21600),ylabel=r'$\log_{10}$ amplitude',xlabel='Order along the coordinate circle')
    a.set_xticks([0,4000,8000,12000,16000,21600],['0','4,000','8,000','12,000','16,000','21,600'])
    a.set_yticks([0,-5,-10,-15])
    a.legend(loc='upper center',fontsize=9)
    order=[('cib4','Single CIB',TEAL),('y4','Standard y',BLUE),
           ('triple','Triple',INK),('tsznull','Temperature',RUST)]
    for j,(layer,name,col) in enumerate(order):
        p=known[(known.n==512)&(known.ell==known.edge)&(known.layer==layer)]
        z=moving[(moving.n==512)&(moving.layer==layer)]
        z=z[z.ell==z.ell.min()]
        values=[p[p.multiple==1]['count'].sum(),p[p.multiple==2]['count'].sum(),z.positive.sum()]
        for i,count in enumerate(values):
            b.barh(3-j+(.24-i*.24),100.*count/2205,height=.205,color=[BLUE,TEAL,RUST][i],
                   label=['Near Nyquist','Twice rounding','Carrier set'][i] if j==0 else None)
            b.text(100.*count/2205+1.,3-j+.24-i*.24,f'{count:,}',va='center',fontsize=8.5)
    b.set_yticks([3,2,1,0],[name for layer,name,col in order])
    b.set(xlim=(0,84.),ylim=(-.53,3.53),xlabel='Strips excluding the model (%)')
    b.set_title('b   Positive lower bounds among 2,205 strips',loc='left',pad=10)
    b.spines['left'].set_visible(False)
    b.tick_params(axis='y',length=0)
    b.legend(loc='lower right',fontsize=8.3)
    primary=read('act_filter_precision_strips')
    for key,name,col,mark in AREAS:
        v=np.sort(primary[primary.area==key].ratio.to_numpy())
        c.step(v,100.*np.arange(len(v),0,-1)/len(v),where='pre',color=col,label=name,lw=1.45)
        c.plot(v[-1],100./len(v),marker=mark,color=col,ms=4.)
        for cap,ls in [(.001,'-'),(1.,'--')]:
            q=native[(native.area==key)&(native.cap==cap)&(native.degree==4000)]
            q=q[q.positive>0]
            d.plot(q.multiple,100.*q.share,c=col,marker=mark,ms=4.8,lw=1.25,ls=ls,
                mfc=col if cap<1. else 'white',label=(name+'   '+(r'$10^{-3}$' if cap<1. else '1')))
    c.axvline(1.,ls=':',color=INK)
    c.set(xlim=(0.,2.8),ylim=(.049,130.),yscale='log',xlabel='Signal after leakage allowance / rounding bound',
          ylabel='Strips at or above ratio (%)')
    c.set_yticks([.1,1,10,100],['0.1','1','10','100'])
    c.set_title('c   Triple y at 4,000, near Nyquist',loc='left',pad=10)
    c.legend(loc='upper right',fontsize=9)
    d.set(xlim=(.87,78),ylim=(.00011,30.),xscale='log',yscale='log',
          xlabel='Multiplier of the rounding allowance',
          ylabel='Pixel uses excluding model (%)')
    d.set_xticks([1,2,4,8,16,32,64],['1','2','4','8','16','32','64'])
    d.set_yticks([.001,.01,.1,1,10],['0.001','0.01','0.1','1','10'])
    d.set_title('d   Triple y at 4,000, local differences',loc='left',pad=10)
    d.legend(ncol=2,loc='upper right',fontsize=8.,title='Amplitude cap',title_fontsize=8.,
             handlelength=1.45,columnspacing=.8)
    d.minorticks_off()
    save(fig,'act_filter_precision')


if __name__=='__main__':
    run()
