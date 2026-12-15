"""Figures for the DESI completeness study. All y axes use the report units."""
from .paper_figures import (
    GREY, GRID, INK, LIGHT, Y,
    axes, canvas, estimate, forest, heading, interval, key, one, save, select,
)

PRIMARY = dict(width=6, offset=0)
JOINT = ("lo", "hi")


def weight():
    fig = canvas(2.29)
    heading(fig, .005, "(a)  Mean relative to randoms")
    heading(fig, .535, "(b)  Change by Galactic cap")
    a = forest(fig, .119, .469, ["Equal", "Local", "Catalogue"], (16, 38.7),
               [16, 20, 24, 28, 32, 36], "Aperture " + r"$y$ " + Y, ref=None, top=.815, bottom=.255)
    b = forest(fig, .637, .978, ["North", "South", "Both"], (-.6, 22.5),
               [0, 5, 10, 15, 20], "Change from equal " + Y, top=.75, bottom=.255)
    key(fig, .63, .836, "Local", INK, "o")
    key(fig, .782, .836, "Catalogue", GREY, "s", hollow=True)
    options = [("unit", GREY, "D"), ("local_c", INK, "o"), ("catalogue", GREY, "s")]
    for j, (stat, color, marker) in enumerate(options):
        query = dict(pop="difference", sample="full", field="y4")
        point = one("lrg_parent_levels", stat=stat, area="joint", **query)
        interval(a, j, estimate(point, 1000), color, marker, hollow=stat == "catalogue")
        if stat != "unit":
            for i, area in enumerate(["NGC", "SGC", "joint"]):
                row = one("lrg_parent_levels", stat="change_"+stat, area=area, **query)
                interval(b, i+(j-1.5)*.31, estimate(row, 1000), color, marker,
                         hollow=stat == "catalogue")
    b.axhline(1.5, lw=.7, color=GRID)
    save(fig, "weight", "Compton-y levels and changes under spectroscopic weighting")


def depth():
    fig = canvas(2.49)
    heading(fig, .005, "(a)  Tile coverage")
    heading(fig, .543, "(b)  Treatment of large weights")
    a = axes(fig, .096, .464, bottom=.232, top=.793, grid=None)
    a.set(xlim=(0, 25), ylim=(0, 25), xticks=[0, 5, 10, 15, 20, 25],
          yticks=[0, 5, 10, 15, 20, 25], ylabel="Direct change " + Y,
          xlabel="Weight redistributed [%]")
    for tile, label in zip(("one", "two", "three", "four_plus"), ("1 tile", "2", "3", "4+")):
        group = one("radio_increment_support", area="joint", tile=tile, zbin=-1)
        row = one("radio_increment_effects", metric=tile, radius=2.1, field="y4", size=False)
        x = 100 * float(group["q"])
        y = 1000 * float(row["value"])
        a.errorbar(x, y, yerr=1000*float(row["se"]), fmt="o", ms=5,
                   color=INK, elinewidth=1.05, capsize=2.4)
        a.annotate(label, (x, y), xytext=(-6, 0) if tile == "one" else (7, 0),
                   ha="right" if tile == "one" else "left", va="center",
                   textcoords="offset points", color=INK, size=9.5)
    b = forest(fig, .621, .975, [r"$C=2$", r"$C=3$", r"$C=4$"], (-.3, 11.5),
               [0, 2, 4, 6, 8, 10], "Direct change " + Y, bottom=.232)
    key(fig, .613, .84, "Drop above", INK, "s")
    key(fig, .81, .84, "Cap at", GREY, "o", hollow=True)
    q = dict(area="joint", radius=2.1, field="y4", limit=0)
    baseline = one("radio_tail_effects", metric="direct", **q)
    b.axvline(1000*float(baseline["value"]), color=GREY, lw=1., ls="--")
    for i, c in enumerate([2, 3, 4]):
        for metric, dy, col, marker in [("survive", -.155, INK, "s"), ("clip", .155, GREY, "o")]:
            row = one("radio_tail_effects", metric=metric+str(c), **q)
            interval(b, i+dy, estimate(row, 1000), col, marker, hollow=metric == "clip")
    save(fig, "depth", "Tile coverage and large completeness weights in the matched sample")


def order():
    fig = canvas(2.43)
    heading(fig, .005, "(a)  Excess alignments")
    heading(fig, .526, "(b)  Contribution to the stack")
    a = forest(fig, .152, .471, ["In front", "Behind", "Difference"],
               (-25, 45), [-20, 0, 20, 40], "Relative excess [%]", bottom=.242)
    b = forest(fig, .645, .971, ["In front", "Behind", "Sum"],
               (-.12, 1.32), [0, .4, .8, 1.2], "Contribution " + Y, bottom=.242)
    key(fig, .144, .836, "Equal", GREY, "o", hollow=True)
    key(fig, .302, .836, "Local", INK, "s")
    key(fig, .589, .836, "Incidence", INK, "o")
    key(fig, .80, .836, "Residual", GREY, "s", hollow=True)
    for ax in (a, b):
        ax.axhline(1.5, lw=.7, color=GRID)
    for i, kind in enumerate(["foreground", "background", "difference"]):
        for j, (name, col, marker) in enumerate([("equal", GREY, "o"), ("weighted", INK, "s")]):
            row = one("lrg_relative_test", family="ratios", order=kind, stat=name, **PRIMARY)
            interval(a, i+(j-.5)*.32, estimate(row, 100, band=JOINT), col, marker, hollow=j == 0)
        for j, (name, col, marker) in enumerate([("predicted", INK, "o"), ("residual", GREY, "s")]):
            row = one("lrg_relative_test", family="fields", order=kind if i < 2 else "sum",
                      stat=name, **PRIMARY)
            interval(b, i+(j-.5)*.32, estimate(row, 1000, band=JOINT), col, marker, hollow=j == 1)
    save(fig, "order", "Foreground and background ACT cluster alignments")


def orbit():
    fig = canvas(2.65)
    heading(fig, .005, "(a)  Change by cluster offset")
    heading(fig, .526, "(b)  Centred contribution")
    key(fig, .090, .842, "In front", INK, "o")
    key(fig, .274, .842, "Behind", GREY, "s", hollow=True)
    a = axes(fig, .1, .469, bottom=.225)
    a.set(xlim=(-.04, 2.16), ylim=(-14, 100), xticks=[0, .5, 1, 1.5, 2],
          yticks=[0, 25, 50, 75, 100], xlabel="Distance [arcmin]", ylabel="Change per million")
    a.axhline(0, color=GREY, lw=.8)
    for order, color, marker in [("foreground", INK, "o"), ("background", GREY, "s")]:
        values = select("lrg_orbit_profile", term="dp", order=order)
        if len(values) != 6:
            raise ValueError("six radial bins required")
        for row in values:
            lo, hi = float(row["inner"]), float(row["outer"])
            mid = (lo + hi) / 2
            val, se = 1.e6*float(row["value"]), 1.e6*float(row["se"])
            # The two symbols refer to the same bin. Preserve the true edges.
            centre = mid + (-.12 if marker == "o" else .12)*(hi-lo)
            a.hlines(val, lo, hi, lw=1.05, color=color)
            a.errorbar(centre, val, yerr=se, fmt=marker, ms=4, color=color, elinewidth=1.,
                       mfc="white" if order == "background" else color, capsize=2)
    b = forest(fig, .665, .975, ["Radius", "Within bin", "Direction", "Total"], (-.17, .79),
               [0, .2, .4, .6], "Contribution " + Y, bottom=.225, top=.79)
    b.axhline(2.5, color=GRID, lw=.75)
    for j, label in enumerate(["radius", "system", "angle", "residual"]):
        row = one("lrg_orbit_test", term=label, **PRIMARY)
        interval(b, j, estimate(row, 1000, band=JOINT), GREY if j < 3 else INK,
                 "o" if j < 3 else "D")
    save(fig, "orbit", "Radial and directional components of the separated-redshift contribution")


def calibration():
    fig = canvas(2.82)
    heading(fig, .005, "(a)  Regional predictions")
    heading(fig, .537, "(b)  Accuracy after scaling")
    key(fig, .13, .845, "Unscaled", GREY, "o", hollow=True)
    key(fig, .323, .845, "Scaled", INK, "s")
    key(fig, .586, .845, "Lower margin", INK, "o")
    key(fig, .793, .845, "Upper margin", GREY, "s", hollow=True)
    labels = ["Compatible 1", "Compatible 2", "Separated 1", "Separated 2"]
    a = forest(fig, .15, .492, labels, (46, 157), [60, 80, 100, 120, 140],
               "Prediction / observation [%]", ref=100, bottom=.211, top=.775)
    a.axvspan(80, 120, facecolor=LIGHT, lw=0, zorder=0)
    b = forest(fig, .663, .974, labels, (-.22, 2.65), [0, .5, 1., 1.5, 2., 2.5],
               "Margin " + Y, bottom=.211, top=.775)
    for ax in (a, b):
        ax.axhline(1.5, color=GRID, lw=.75)
    for i, (order, region) in enumerate((o, r) for o in ("compatible", "separated")
                                         for r in ("first", "second")):
        q = dict(order=order, region=region, **PRIMARY)
        for j, model in enumerate(["score", "amplitude"]):
            r = one("lrg_amplitude_ratios", model=model, pop="difference", **q)
            if r["kind"] != "bounded":
                raise ValueError("Fieller set is unbounded")
            y = i+(j-.5)*.335
            interval(a, y, estimate(r, 100, band=JOINT), INK if j else GREY,
                     "s" if j else "o", hollow=j == 0)
            t = one("lrg_amplitude_test", term="below_upper" if j else "above_lower",
                    family="precision", **q)
            interval(b, y, estimate(t, 1000, band=JOINT), GREY if j else INK,
                     "s" if j else "o", hollow=j == 1)
    save(fig, "calibration", "Forecast calibration by cluster amplitude across ACT regions")


def example_data():
    import numpy as np

    info = {k: float(v) for k, v in one("lrg_example_site").items()}
    data = select("lrg_example_field")
    width = len(set(r["i"] for r in data))
    def grid(key):
        return np.array([float(r[key] or "nan") for r in data]).reshape(-1, width)
    x, y, v, zone, area = (grid(k) for k in ("west", "north", "dy", "zone", "area"))
    if not (np.all(np.diff(x, axis=1) > 0) and np.all(np.diff(y, axis=0) > 0)):
        raise ValueError("unexpected map orientation")
    for k, value in [(1, info["contrast"]), (-1, 0.)]:
        measured = np.average(v[zone == k], weights=area[zone == k])
        if not abs(value-measured) < 1.e-7:
            raise ArithmeticError("relative field has wrong disk or annulus mean")
    return info, x, y, v


def field_map(fig, ax, cax, *, font=9.5, ink=INK, cmap="gray"):
    import math
    import numpy as np
    import matplotlib.patheffects as effects
    from matplotlib.patches import Circle
    from matplotlib.ticker import MaxNLocator

    info, x, y, v = example_data()
    inside = (abs(x) < 6.25) & (abs(y) < 6.25)
    view = v[inside]
    lo, hi = np.nanmin(view), np.nanmax(view)
    if not lo < 0 < hi:
        raise ValueError("invalid contrast")
    image = ax.pcolormesh(x, y, v, shading="nearest", rasterized=True,
                          vmin=lo, vmax=hi, cmap=cmap)
    ax.set(xlim=(-6, 6), ylim=(-6, 6), aspect="equal")
    ax.set_axis_off()
    outline = [effects.withStroke(linewidth=font*.225, foreground=ink)]
    for radius, style in ((2.1, "-"), (math.sqrt(2.)*2.1, (0, (4, 2)))):
        ring = Circle((0., 0.), radius, fc="none", ec="white", lw=.111*font, ls=style,
                      path_effects=outline)
        ax.add_patch(ring)
    for marker, u, w in (("+", 0., 0.), ("x", info["west"], info["north"])):
        ax.plot(u, w, marker, color=ink, ms=font*1.15, mew=font*.43)
        ax.plot(u, w, marker, color="white", ms=font*1.05, mew=font*.21)
    ax.plot([-5.23, -3.23], [-5.28, -5.28], lw=font*.23, c="white",
            path_effects=[effects.withStroke(linewidth=font*.4, foreground=ink)])
    ax.text(-4.23, -4.96, "2′", color="white", ha="center", va="bottom", size=font,
            path_effects=outline)
    cb = fig.colorbar(image, cax=cax, orientation="horizontal")
    cb.locator = MaxNLocator(nbins=4)
    cb.update_ticks()
    cb.ax.tick_params(labelsize=font, length=font*.27, pad=font*.31)
    cb.set_label(r"$y$ relative to annulus  [$10^{-6}$]", size=1.04*font, labelpad=font*.24)
    return info


def redshift():
    fig = canvas(3.19)
    heading(fig, .005, "(a)  A foreground ACT cluster")
    heading(fig, .488, "(b)  Adverse redshift assignments")
    ax = fig.add_axes([.064, .258, .301, .588])
    bar = fig.add_axes([.063, .194, .304, .029])
    site = field_map(fig, ax, bar)
    for x, text in ((.038, "+  LRG"), (.242, "×  ACT")):
        val = site["z" if "LRG" in text else "zc"]
        fig.text(x, .879, text+"   "+r"$z=$"+f"{val:.3f}", va="center", size=9.5)
    a = axes(fig, .58, .964, bottom=.184, top=.81)
    ticks = [0, 25, 50, 75, 100, 125]
    a.set_xticks(ticks, [str(k) for k in ticks])
    a.set_xlim(-3., 128.)
    a.set_xlabel("Maximum number of affected centres")
    a.set_ylabel("Minimum contribution "+Y)
    a.minorticks_off()
    a.axhline(0., color=INK, lw=.8)
    key(fig, .564, .88, "All centres", INK, "o", line="-")
    key(fig, .764, .88, "Photometric only", GREY, "s", line="--", hollow=True)
    for pop, color, marker in [("all", INK, "o"), ("photometric", GREY, "s")]:
        path = select("lrg_redshift_curve", field="y4", population=pop)
        ks = [int(r["k"]) for r in path if int(r["k"]) <= 125]
        if ks != list(range(126)):
            raise ValueError("redshift budget")
        ys = [1000*float(path[k]["lower"]) for k in ks]
        a.plot(ks, ys, markevery=25, color=color, lw=1.05, marker=marker, ms=4.,
               ls="--" if pop == "photometric" else "-",
               mfc="white" if pop == "photometric" else color, mew=1.)
    a.margins(y=.11)
    save(fig, "redshift", "Example of projected alignment and sensitivity to adopted cluster redshifts")


def pair_data():
    return one("lrg_boss_pairs_effects", area="all", field="y4")


def pair_response(p, info):
    """If the larger measured aperture is retained with probability p in every pair."""
    n = float(info["n"])
    pairs = float(info["pairs"])
    doubled = (2.*p-1.) * float(info["worst_double"])*1000.
    visible = -float(info["shortfall"])*1000. + .5*doubled*n/(n-pairs)
    return visible, doubled


def pairs():
    import numpy as np

    info = pair_data()
    fig = canvas(2.39)
    heading(fig, .005, "(a)  Choice of survivor")
    heading(fig, .531, "(b)  Selection by aperture value")
    key(fig, .145, .835, "Equal", INK, "o")
    key(fig, .294, .835, "Doubled", GREY, "s", hollow=True)
    key(fig, .623, .835, "Equal", INK, "o", line="-")
    key(fig, .782, .835, "Doubled", GREY, "s", line="--", hollow=True)
    a = forest(fig, .144, .454, ["Fair coin", "Brighter", "Lower "+r"$z$"],
               (-3.8, 1.45), [-3, -2, -1, 0, 1], "Mean error "+Y, bottom=.245, top=.735)
    for k, tag in enumerate(["fair", "bright", "low_z"]):
        v, w = pair_response(.5, info) if k == 0 else (
            1000*float(info["bias_"+s+"_"+tag]) for s in ["equal", "double"])
        a.plot([v, w], [k, k], color=GREY, lw=.95)
        a.plot(v, k, "o", ms=5., color=INK)
        a.plot(w, k, "s", ms=4.9, mew=1.2, color=GREY, mfc="white")
    q = (1. + float(info["rho_critical"]))/2.
    b = axes(fig, .598, .974, bottom=.245, top=.735)
    f = np.linspace(.40, .60, 201)
    v, w = pair_response(f, info)
    b.plot(f*100., abs(v), color=INK, lw=1.05, marker="o", ms=3.9, markevery=50)
    b.plot(f*100., abs(w), color=GREY, lw=1.05, ls="--", marker="s", mfc="white",
           ms=4., markevery=50)
    b.axvline(q*100., color=GREY, lw=.8, zorder=0)
    b.text(q*100.+.6, 5.63, f"{q:.1%}", ha="left", va="top", size=9.5)
    b.set(xticks=[40, 45, 50, 55, 60], xlim=(39.4, 60.6), ylim=(-.28, 6.55), yticks=[0, 2, 4, 6],
          xlabel="Larger aperture value retained (%)", ylabel="Absolute bias "+Y)
    save(fig, "pairs", "Known-population bias under controlled hiding of one member per CMASS pair")


def run():
    weight()
    depth()
    order()
    orbit()
    calibration()
    redshift()
    pairs()
