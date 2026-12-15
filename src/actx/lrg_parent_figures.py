"""Z143. Uniform red-galaxy stacks and the tests on additional redshifts."""
from .completeness_figures import read, save, lookup, BLUE, RUST, GREY, TEAL, INK
from .microwave_center_figures import canvas
from .radio_symmetric_figures import layout


def point(ax, row, y, color, marker, interval=False, label=None):
    half = row.hi - row.value if interval else 1.96*row.se
    ax.errorbar(row.value*1000., y, xerr=half*1000., c=color, fmt=marker, ms=5.2,
                capsize=2.5, lw=1.55, label=label, zorder=4)


def run():
    fig, (a,b,c,d) = canvas()
    fig.set_size_inches(12., 8.05)
    fig.subplots_adjust(left=.145, right=.963, top=.921, bottom=.098, wspace=.58, hspace=.55)
    rows = read("lrg_parent_levels").query("pop == 'difference' and field == 'y4'")
    tests = read("lrg_parent_test")
    for i, (mode, tag, col, marker) in enumerate([
            ("unit", "Equal", GREY, "D"), ("local_c", "Local C", TEAL, "o"),
            ("catalogue", "Catalogue", RUST, "s")]):
        for j, sample in enumerate(["full","radio_clear","clusters_kept"]):
            r = lookup(rows, area="joint", sample=sample, stat=mode)
            point(a, r, -j+.21*(1-i), col, marker, label=tag if j==0 else None)
        if mode == "unit":
            continue
        for j, sample in enumerate(["full","core","ends"]):
            r = lookup(tests, sample=sample, mode=mode, width=6, offset=0)
            point(b, r, -j+.3*(1.5-i), col, marker, True)
        for j, area in enumerate(["NGC","SGC"]):
            r = lookup(rows, area=area, sample="full", stat="change_"+mode)
            point(c, r, -j+.3*(1.5-i), col, marker)
        for j, (_, row) in enumerate(tests.query("sample=='ends' and mode==@mode").iterrows()):
            x = j+.16*(i-1.5)
            d.plot(x, 1000.*row.lo, marker=marker, color=col, ms=5.5, lw=0)
            d.vlines(x, 0., 1000.*row.lo, color=col, lw=1.25)
    names = ["Full range", "NVSS cut", "Keep clusters"]
    layout(a, names, "a    Galaxy less random", "Mean y in the 2.1′ aperture   [10⁻⁹]", (11.,60.))
    a.set_ylim(-2.6,1.47)
    a.legend(loc="upper center", ncol=3, handletextpad=.22, columnspacing=1.2, fontsize=9.6)
    layout(b, ["Full range","Central","Ends"], "b    Six simultaneous tests",
           "Change in y   [10⁻⁹]", (-1.,19.7))
    layout(c, ["North cap","South cap"], "c    Same estimator in each cap",
           "Change in y   [10⁻⁹]", (0.,23.))
    d.set_title("d    Ends of the redshift range",loc="left",pad=11)
    d.axhline(0., color=GREY, lw=.9)
    d.set(xticks=range(7), xticklabels=["6°","12°","12°∗","18°","18°∗","24°","24°∗"],
          ylabel="Joint lower limit   [10⁻⁹]", xlabel="Block width    (∗ shifted origin)",
          ylim=(-.49,2.35), xlim=(-.5,6.5))
    save(fig, "lrg_parent")


if __name__ == "__main__":
    run()
