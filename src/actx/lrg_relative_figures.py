"""Z146. Exposures at separated redshift per chance alignment."""
from .lrg_alignment_figures import point, canvas, layout, read, lookup, save, BLUE, TEAL, GREY, RUST, INK


def run():
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(12.4, 8.3)
    fig.subplots_adjust(left=.155, right=.962, top=.921, bottom=.092, wspace=.64, hspace=.55)
    test = read("lrg_relative_test").query("width==6")
    effect = read("lrg_relative_effects").query("sample=='ACT' and case=='all' and stat=='change'")
    names = ["Cluster in front","Cluster behind","Front − behind"]
    for i, order in enumerate(["foreground","background","difference"]):
        for off, mode, col, marker in [(-.14,"equal",GREY,"o"),(.14,"weighted",TEAL,"s")]:
            point(a, lookup(test,order=order,stat=mode), i+off, col,100.,True,marker)
        point(b,lookup(test,order=order,stat="change"),i, INK if i==2 else RUST,100.,True,"s")
    layout(a, names,"a    Excess per chance alignment","Equal (circle) and weighted (square)   [%]",(-24,43))
    layout(b, names,"b    Effect of weighting","Change in excess   [percentage points]",(-6,21))
    for i, radius in enumerate(["inner","middle","outer"]):
        point(c,lookup(effect,radius=radius,order="separated"),i,BLUE,100.)
    layout(c,["0–2.1′","2.1–5′","5–10′"],"c    Both redshift orders combined",
           "Change in excess   [percentage points]",(-1.3,17.4))
    for i, order in enumerate(["foreground","background","sum"]):
        point(d,lookup(test,order=order,stat="predicted"),i-.14,TEAL,1000.,True,"s")
        point(d,lookup(test,order=order,stat="residual"),i+.14,RUST,1000.,True,"o")
    layout(d,names[:2]+["Total"],"d    Microwave response within 2.1′",
           "Predicted (square) and residual (circle)   [10⁻⁹]",(-.10,1.29))
    for ax in [a,b,d]:
        ax.axhline(-1.5, color=GREY,lw=.6,alpha=.55)
    save(fig,"lrg_relative")


if __name__ == "__main__":
    run()
