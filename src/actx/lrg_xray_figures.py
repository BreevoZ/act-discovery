"""Z145. eRASS1 transfer outside and across the ACT cluster mask."""
import matplotlib.pyplot as plt
from .completeness_figures import read, save, lookup, RUST, GREY, TEAL, INK
from .radio_symmetric_figures import layout
from .lrg_alignment_figures import point


def run():
    fig, (left, right) = plt.subplots(1,2,figsize=(11.7,4.95))
    fig.subplots_adjust(left=.165,right=.966,top=.80,bottom=.20,wspace=.61)
    data = read("lrg_xray_test").query("width==6")
    labels = ["Compatible","Separated","Compatible","Separated"]
    for ax, field, factor in [(left,"probability",1.e6), (right,"y4",1.e3)]:
        for i,sample in enumerate(["outside","inclusive"]):
            for j,dz in enumerate(["compatible","separated"]):
                r = lookup(data,dz=dz,field=field,sample=sample)
                col = TEAL if not j else RUST
                point(ax,r,(2.45*i+j),col,factor,True,"s" if not i else "o")
        ax.axhline(-1.39, color=GREY, lw=.7)
        for p,lab in [(.64,"Beyond 10′ from ACT clusters"),(-1.99,"Including ACT sightlines")]:
            ax.text(0.,p,lab,ha="left",va="bottom",color=INK,fontsize=9.6,
                    fontweight="bold",bbox=dict(facecolor="white",edgecolor="none",pad=.6),transform=ax.get_yaxis_transform())
    for ax, title, xlabel, xlim in [
            (left,"a    X-ray alignment","Change in probability   [per million]",(-45.,310.)),
            (right,"b    Microwave contribution","Change in y   [10⁻⁹]",(-.30,2.8))]:
        layout(ax,labels,title,xlabel,xlim)
        ax.set_yticks([0,-1,-2.45,-3.45],labels)
        ax.set_ylim(-4.07,1.42)
        ax.set_title(title,loc="left",pad=19)
    save(fig,"lrg_xray")


if __name__ == "__main__":
    run()
