"""ACT filters. All four figures use the unrounded numerical records."""
import numpy as np

from .paper_figures import (
    GREY, INK, LIGHT,
    axes, canvas, heading, key, one, save, select,
)

# Each layer keeps its symbol and dash pattern across figures.
LAYERS = (
    ("y4", r"$y$", 17000, INK, "o", "-"),
    ("tsznull", r"$T$", 17000, GREY, "^", "--"),
    ("cib4", r"$y_1$", 11000, INK, "s", "-."),
    ("triple", r"$y_3$", 4000, GREY, "D", ":"),
)


def layer_key(fig, x):
    for j, (_, label, _, color, marker, style) in enumerate(LAYERS):
        key(fig, x+j*.089, .838, label, color, marker, line=style)


def values(rows, field):
    x = np.array([float(r[field]) for r in rows])
    if not x.size or not np.isfinite(x).all():
        raise ValueError(("missing figure series", field))
    return x


def band():
    fig = canvas(2.45)
    heading(fig, .004, "(a)  Power along parallels")
    heading(fig, .535, "(b)  Fit relative to aperture")
    layer_key(fig, .114)
    key(fig, .592, .838, "Raw", GREY, "o", hollow=True)
    key(fig, .736, .838, "Calibrated", INK, "s")
    a = axes(fig, .109, .472, bottom=.234, top=.757)
    a.set(yscale="log", xlim=(0, 21.2), ylim=(1.e-15, 40), xticks=[0, 5, 10, 15, 20],
          yticks=10.**np.arange(-15, 2, 3), xlabel=r"Multipole  $\ell\,/\,1000$",
          ylabel="Relative strip power")
    a.minorticks_off()
    b = axes(fig, .606, .978, bottom=.234, top=.757, grid="x")
    b.set_xscale("log")
    b.set_xticks([.001, .01, .1, 1, 10, 100],
                 [r"$10^{-3}$", r"$10^{-2}$", "0.1", "1", "10", "100"])
    b.set(xlim=(.0006, 110.), ylim=(3.55, -.55), xlabel="Background power ratio")
    b.set_yticks(range(4), [s[1] for s in LAYERS])
    b.tick_params(axis="y", length=0)
    b.spines["left"].set_visible(False)
    b.minorticks_off()
    b.axvline(1, color=INK, lw=.83)
    for j, (layer, label, cutoff, color, mark, style) in enumerate(LAYERS):
        rows = select("act_filter_strips_main", area="north", direction="east",
                      n=512, degree=8, layer=layer)
        ell = (values(rows, "lo")+values(rows, "hi"))/2000
        a.plot(ell, values(rows, "relative"), color=color, linestyle=style, lw=1.05,
               marker=mark, ms=3.9, mew=.35, markevery=(j, 6))
        row = one("act_filter_band_main", area="north", layer=layer, limit=cutoff, roll=0)
        x, y = float(row["unscaled"]), float(row["ratio"])
        b.plot([x, y], [j-.115, j+.115], lw=1.15, color=GREY, zorder=2)
        b.plot(x, j-.115, "o", color=GREY, mfc="white", ms=4.4, zorder=4)
        b.plot(y, j+.115, "s", color=INK, ms=4., zorder=4)
    save(fig, "band", "Angular support and background power before and after calibration")


def phase():
    fig = canvas(2.54)
    heading(fig, .004, "(a)  Model response")
    heading(fig, .524, "(b)  Observed background power")
    key(fig, .076, .842, "Sweep", INK, "o", hollow=True)
    key(fig, .24, .842, "First cosine", GREY, "", line="-")
    key(fig, .537, .842, "Fit", INK, "o", line="-")
    key(fig, .649, .842, "Aperture", GREY, "s", line="--")
    key(fig, .818, .842, "", INK, "o", hollow=True)
    key(fig, .837, .842, "Native", GREY, "s", hollow=True)
    a = axes(fig, .108, .458, bottom=.224, top=.755)
    b = axes(fig, .612, .974, bottom=.224, top=.755)
    for ax in (a, b):
        ax.set(xlim=(-.53, .53), xlabel="Row phase [pixels]")
        ax.set_xticks([-.5, -.25, 0, .25, .5], ["−0.5", "−0.25", "0", "0.25", "0.5"])
    a.set(ylim=(-17., 22.), yticks=[-15, -10, -5, 0, 5, 10, 15, 20],
          ylabel=r"Mean response  [$10^{-3}$]")
    a.axhline(0, color=GREY, lw=.65)
    phase_rows = select("act_filter_phase_curve", area="north", layer="triple", limit=4000,
                        n=32, taper=0, axis="y")
    pred = one("act_filter_alias_main", area="north", layer="triple", taper=0, mode=1)
    mean = values(phase_rows, "mean")
    x = np.linspace(-.5, .5, 201)
    a.plot(x, 1000*(mean.mean()+float(pred["predicted"])*np.cos(2*np.pi*x)), c=GREY, lw=1.05)
    a.plot(values(phase_rows, "x"), 1000*mean, "o", ms=3.1, color=INK, mfc="white", mew=.85)
    b.set(ylim=(0., 2.02), yticks=[0, .5, 1, 1.5, 2], ylabel="Relative mean square")
    for method, color, marker, style in (("matched", INK, "o", "-"), ("disk", GREY, "s", "--")):
        translated = select("act_filter_translate_curve", area="north", case="main", method=method)
        native = select("act_filter_alias_power_curve", layer="triple", area="north", case="main",
                        axis="row", method=method)
        xx, yy = (values(translated, n) for n in ("phase", "relative"))
        if not np.array_equal(xx, np.arange(8)/8-.5):
            raise ValueError("Unexpected row shifts")
        # Repeat the first phase at the opposite periodic boundary for the line only.
        b.plot(np.r_[xx, .5], np.r_[yy, yy[0]], c=color, lw=1.05, ls=style, marker=marker,
               markevery=range(8), ms=4., mew=.5, zorder=3)
        b.plot(values(native, "center"), values(native, "relative"),
               marker, ms=3.3, mfc="white", mec=color, mew=.85, zorder=2)
    save(fig, "phase", "First row harmonic of the model and grid dependence of ACT power")


def tolerance():
    fig = canvas(2.36)
    heading(fig, .004, "(a)  Grid dependence")
    heading(fig, .515, "(b)  Sensitivity to source width")
    key(fig, .124, .838, "North", INK, "o")
    key(fig, .289, .838, "South", GREY, "s", hollow=True)
    layer_key(fig, .603)
    a = axes(fig, .151, .458, bottom=.24, top=.747, grid="x")
    a.set_xscale("log")
    a.set_xticks([.5, 1, 2, 5, 10, 20, 50, 100], ["0.5", "1", "2", "5", "10", "20", "50", "100"])
    a.minorticks_off()
    a.set(ylim=(2.5, -.5), xlim=(.47, 115.), xlabel="Power varying with phase [%]")
    a.set_yticks(range(3), ["Free fit", "Constrained", "Aperture"])
    a.spines["left"].set_visible(False)
    a.tick_params(axis="y", length=0)
    for j, method in enumerate(("free", "robust", "disk")):
        for area, shift, color, marker in (("north", -.115, INK, "o"), ("south", .115, GREY, "s")):
            row = one("act_filter_robust_phase", method=method, area=area, taps=16)
            a.plot(float(row["fraction"])*100., j+shift, marker, ms=4.8, color=color,
                   mfc=color if area == "north" else "white", mew=1.1)
    b = axes(fig, .61, .975, bottom=.24, top=.747)
    b.set(xlim=(.76, 2.035), xticks=[.8, 1., 1.2, 1.4, 1.6, 1.8, 2.],
          ylim=(.5, 1.12), yticks=[.5, .6, .7, .8, .9, 1., 1.1],
          xlabel=r"Width relative to beam  $u$", ylabel="Calibrated power ratio")
    b.axvline(1., color=GREY, lw=.8)
    for layer, label, _, color, mark, style in LAYERS:
        rows = select("act_filter_robust_signal", area="north", layer=layer, case="width", method="robust")
        rows = [r for r in rows if .8 <= float(r["value"]) <= 2.]
        b.plot(values(rows, "value"), values(rows, "ratio"), color=color, linestyle=style,
               lw=1.05, marker=mark, ms=4.2, mew=.3, markevery=[0, 4, 8, len(rows)-1])
    save(fig, "tolerance", "Grid dependence with constrained fits and a test outside the assumed profile")


def stack_spectra(area, layer):
    rows = select("act_filter_stack_window", area=area, layer=layer, case="main")
    ell = values(rows, "ell")
    if not np.array_equal(ell, np.arange(1024)):
        raise ValueError("Unexpected range of mark degrees")
    a, v = values(rows, "A"), values(rows, "V")
    if not (a > 0).all() or not (v >= 0).all():
        raise ValueError("Unexpected mark power")
    start = np.arange(2, 513)
    bands = []
    for x in (a, v):
        p = np.r_[0, np.cumsum((2*ell+1)*x)]
        bands.append(p[2*start]-p[start])
    return v/a, start, bands[1]/(.95**2*bands[0])


def stack():
    fig = canvas(2.55)
    heading(fig, .004, "(a)  Single degrees in southern " + r"$y$")
    heading(fig, .526, "(b)  Bands of constant power")
    key(fig, .045, .839, "5% allowance", INK, "", line="-")
    key(fig, .26, .839, "Site limits", GREY, "", line="--")
    a = axes(fig, .097, .475, bottom=.23, top=.752)
    b = axes(fig, .609, .979, bottom=.23, top=.752)
    a.set(xlim=(30, 130), ylim=(.4, 1.145), xticks=[32, 48, 64, 80, 96, 112, 128],
          yticks=[.4, .6, .8, 1.], xlabel=r"Mark multipole  $\ell$", ylabel="Variance ratio bound")
    ix = np.arange(32, 129)
    single = stack_spectra("south", "y4")[0][ix]
    row = one("act_filter_stack_signal", area="south", layer="y4", first=32, mode="single")
    a.plot(ix, single/.95**2, color=INK, lw=1.)
    a.plot(ix, single/float(row["lower"])**2, color=GREY, lw=1., ls="--")
    for ell in ix[single > .95**2]:
        a.text(ell, single[ell-32]/.95**2+.015, str(ell), ha="center", va="bottom", color=INK, size=9.3)
    for ax in (a, b):
        ax.axhline(1., color=GREY, lw=.65, zorder=1)
    b.set_xscale("log", base=2)
    b.set_xticks([2, 8, 32, 128, 512], ["2", "8", "32", "128", "512"])
    b.minorticks_off()
    b.set(xlim=(1.83, 551), ylim=(.28, 1.285), yticks=[.4, .6, .8, 1., 1.2],
          xlabel=r"Lower band edge  $a$", ylabel="Variance ratio bound")
    b.axvspan(32, 551, color=LIGHT, zorder=-2)
    b.axvline(32, color=GREY, lw=.65)
    for j, (area, layer, name, color, mark, style) in enumerate((
        ("north", "y4", r"N $y$", INK, "o", "-"),
        ("south", "y4", r"S $y$", GREY, "s", "-."),
        ("north", "tsznull", r"N $T$", INK, "^", "--"),
        ("south", "tsznull", r"S $T$", GREY, "D", ":"),
    )):
        hollow = layer == "tsznull"
        key(fig, .556+.11*j, .839, name, color, mark, line=style, hollow=hollow)
        _, start, bound = stack_spectra(area, layer)
        b.plot(start, bound, c=color, marker=mark, ms=4., mew=.8, lw=1.05,
               mfc="white" if hollow else color,
               linestyle=style, markevery=[0, 6, 30, 126, 510])
    save(fig, "stack", "Single mark degrees and broad bands on fixed ACT backgrounds")


def run():
    band()
    phase()
    tolerance()
    stack()
