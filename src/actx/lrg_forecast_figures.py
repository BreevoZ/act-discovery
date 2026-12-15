"""Z148. Pooled agreement can hide opposite forecast errors."""
from .lrg_alignment_figures import point, canvas, layout, read, lookup, save, BLUE, RUST, GREY, TEAL, INK


def run():
    fig,(a,b,c,d) = canvas()
    fig.set_size_inches(12.,8.15)
    fig.subplots_adjust(left=.164,right=.96,bottom=.094,top=.924,wspace=.62,hspace=.60)
    tests = read("lrg_forecast_test").query("width==6")
    effects = read("lrg_forecast_effects").query("width==6 and pop=='difference'")
    ratios = read("lrg_forecast_ratios").query("width==6 and model=='score'")
    for ax,order,title,xmax in [(a,"compatible","a    Compatible redshifts",8.5),
                                 (b,"separated","b    Separated redshifts",2.48)]:
        for i,reg in enumerate(["first","second","pooled"]):
            for kind,offset,col,symbol in [("observed",-.15,INK,"o"),("score",.15,TEAL,"s")]:
                point(ax,lookup(effects,region=reg,order=order,model=kind),i+offset,col,1000.,False,symbol)
        layout(ax,["Region 1","Region 2","Pooled"],title,
               "Observed (circle) and forecast (square)   [10⁻⁹]",(-xmax*.035,xmax))
        ax.axhline(-1.5,color=GREY,lw=.65,alpha=.6)
    for i,term in enumerate(["radius_step","score_step","radius_error","score_error"]):
        for j,order,col,symbol in [(0,"compatible",TEAL,"s"),(1,"separated",RUST,"o")]:
            point(c,lookup(tests,order=order,term=term),i+(j-.5)*.28,col,1000.,True,symbol)
    layout(c,["Add radius","Add significance","Error, radius","Error, both"],
           "c    Pooled steps and errors","Change in y   [10⁻⁹]",(-.43,1.87))
    c.axhline(-1.5,color=GREY,lw=.65,alpha=.6)
    for i,reg in enumerate(["first","second","pooled"]):
        for j,order,col,symbol in [(0,"compatible",TEAL,"s"),(1,"separated",RUST,"o")]:
            row = lookup(ratios,region=reg,order=order)
            if row.kind!="bounded":
                raise ArithmeticError("unbounded interval")
            d.errorbar(row.value*100,-i+(.5-j)*.29,xerr=[[100*(row.value-row.lo)],[100*(row.hi-row.value)]],
                       fmt=symbol,ms=5.3,capsize=2.5,lw=1.6,color=col,zorder=5)
    d.axvspan(80,120,alpha=.085,color=BLUE,lw=0)
    d.axvline(100,color=GREY,lw=.85)
    d.axhline(-1.5,color=GREY,lw=.65,alpha=.6)
    layout(d,["Region 1","Region 2","Pooled"],"d    Compatibility with a 20% target",
           "Forecast / measured change   [%]",(45,158))
    save(fig,"lrg_forecast")


if __name__=="__main__":
    run()
