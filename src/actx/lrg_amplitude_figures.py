"""Z149. Reference uncertainty, forecast calibration and opposite signs by region."""
from .lrg_alignment_figures import point, canvas, layout, read, lookup, save, BLUE, RUST, GREY, TEAL, INK


def interval(ax,i,mid,lo,hi,color,marker):
    ax.errorbar(100.*mid,-i,xerr=[[100.*(mid-lo)],[100.*(hi-mid)]],color=color,fmt=marker,
                lw=1.6,ms=5.,capsize=2.7,zorder=5)


def run():
    fig,(a,b,c,d) = canvas()
    fig.set_size_inches(12.2,8.2)
    fig.subplots_adjust(left=.160,right=.961,top=.926,bottom=.091,wspace=.65,hspace=.58)
    s = read("lrg_amplitude_summary").query("level=='all' and field=='uncertainty'")
    test = read("lrg_amplitude_test").query("width==6 and family=='calibration'")
    ratios = read("lrg_amplitude_ratios").query("width==6")
    effects = read("lrg_amplitude_effects").query("width==6 and region=='second_first'")
    for i,name in enumerate(["unique","random","LRG"]):
        for j,(region,col,marker) in enumerate([("first",TEAL,"s"),("second",RUST,"o")]):
            row = lookup(s,region=region,pop=name)
            interval(a,i+(j-.5)*.28,row["median"],row.p16,row.p84,col,marker)
    layout(a,["Once per cluster","At randoms","At LRGs"],
           "a    Reference uncertainty","Median and central 68% of catalogue errors   [10⁻⁶]",(6.3,14.6))
    rows = [("first","compatible"),("second","compatible"),("first","separated"),("second","separated")]
    names = ["Compatible  1","Compatible  2","Separated  1","Separated  2"]
    for i,(reg,order) in enumerate(rows):
        for j,(kind,col,marker) in enumerate([("score",GREY,"o"),("amplitude",BLUE,"s")]):
            row = lookup(ratios,model=kind,region=reg,order=order)
            if row.kind!="bounded":
                raise ArithmeticError("unbounded")
            interval(b,i+(j-.5)*.28,row.value,row.lo,row.hi,col,marker)
        point(d,lookup(test,term="error",region=reg,order=order),i,
              RUST if reg=="second" else TEAL,1000.,True,"s" if reg=="first" else "o")
    for ax in [b,d]:
        ax.axhline(-1.5,color=GREY,lw=.65,alpha=.6)
    b.axvspan(80,120,color=BLUE,lw=0,alpha=.09)
    b.axvline(100,color=GREY,lw=.85)
    layout(b,names,"b    Before and after calibration","Prediction / measured change   [%]",(45,160))
    for i,term in enumerate(["error_score","error_continuous","error_uncertainty","error_amplitude"]):
        for j,(order,col,marker) in enumerate([("compatible",INK,"s"),("separated",BLUE,"o")]):
            point(c,lookup(effects,term=term,order=order),i+(j-.5)*.28,col,1000.,False,marker)
    layout(c,["No scaling","Significance","Uncertainty","Amplitude"],"c    Regional difference in error",
           "Error in region 2 less region 1   [10⁻⁹]",(-.65,5.06))
    layout(d,names,"d    Residual after calibration","Measured less predicted change   [10⁻⁹]",(-.43,.921))
    save(fig,"lrg_amplitude")


if __name__=="__main__":
    run()
