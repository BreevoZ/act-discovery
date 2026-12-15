"""Z144. Separating probability changes from weighted map contributions."""
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def point(ax, row, i, col, scale=1000., joint=False, symbol="o"):
    err = row.hi-row.value if joint else 1.96*row.se
    ax.errorbar(row.value*scale, -i, xerr=err*scale, fmt=symbol, color=col,
                capsize=2.6, lw=1.6, ms=5.5, zorder=5)


def run():
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(12.2, 8.3)
    fig.subplots_adjust(left=.158, right=.966, top=.920, bottom=.094, wspace=.63, hspace=.58)
    delta = read("lrg_alignment_budget").query("area=='joint' and pop=='difference' and field=='y4'")
    obs = read("lrg_alignment_effects").query("area=='joint' and pop=='difference' and stat=='change'")
    trial = read("lrg_alignment_test").query("width==6")
    for i, key in enumerate(["inside_term","normalization","denominator","difference"]):
        point(a, lookup(delta,term=key),i,INK if i==3 else BLUE)
    layout(a, ["Within 10′","Local means","Denominator","Net increase"],
           "a    Restoring cluster sightlines", "Change in y   [10⁻⁹]", (-1.75,10.4))
    a.axhline(-2.5, lw=.6, color=GREY, alpha=.6)
    labels = ["Compatible","Separated","Cluster in front","Cluster behind"]
    for i,dz in enumerate(["compatible","separated","foreground","background"]):
        for ax,field,scale in [(b,"probability",1.e6),(c,"y4",1000.)]:
            if i < 2:
                point(ax, lookup(trial,dz=dz,field=field),i,TEAL if i==0 else RUST,scale,True,"s")
            else:
                sub = lookup(obs, radius="inner", case="all", field=field, dz=dz)
                point(ax, sub,i,GREY,scale)
            if i == 0:
                ax.axhline(-1.5, color=GREY, alpha=.6, lw=.6)
    layout(b,labels,"b    Within 2.1′ of a cluster", "Change in probability   [per million]",(-60,1140))
    layout(c,labels,"c    Contribution within 2.1′", "Change in y   [10⁻⁹]",(-.35,6.85))
    for i, key in enumerate(["all","spec","no_public_spec","one","radio_clear","clip3"]):
        point(d,lookup(obs, radius="inner", case=key, field="y4", dz="separated"), i,
              RUST if not i else BLUE)
    layout(d, ["All","Spectroscopic","Omit PublicSpec","Single cluster","Radio clear","C capped at 3"],
           "d    Separated in redshift", "Contribution to y change   [10⁻⁹]",(-.1,1.98))
    save(fig,"lrg_alignment")


if __name__ == "__main__":
    run()
