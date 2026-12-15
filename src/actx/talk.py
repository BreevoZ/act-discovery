"""Render the public talk from numerical records without sky files or network."""
from io import BytesIO
import math
import os
import re

import numpy as np
from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.font_manager import fontManager
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
from matplotlib.text import Text

from .compact import ROOT, staging
from .paper_figures import BASE_STYLE, estimate, one, select
from .paper_filter import LAYERS
from .paper_weights import field_map, pair_data, pair_response
from .talk_pptx import Label, Page, WIDTH as W, HEIGHT as H, presentation

TITLE = "Galaxy stacks on the ACT microwave sky"
INK = "#142D43"
GREY = "#566D7C"
BLUE = "#08689E"
TEAL = "#007565"
RED = "#BA451A"
PLUM = "#785192"
GRID = "#D2DDE3"
LIGHT = "#E5F2F0"
WHITE = "#FFFFFF"
DARK = "#102C41"
SEA = "#84E4CE"
SILVER = "#BCD1DE"
QUIET = "#4C6374"
HIGHLIGHT = "#97531D"
PANEL = "#EFF5F5"
Y = "10⁻⁹"
Y_LABEL = r"[$10^{-9}$]"
PRIMARY = dict(width=6, offset=0)
JOINT = ("lo", "hi")
FAMILY = "Lato" if any(f.name == "Lato" for f in fontManager.ttflist) else "DejaVu Sans"
TALK_STYLE = {
    **BASE_STYLE, "font.family": FAMILY, "font.size": 17, "mathtext.fontset": "dejavusans",
    "axes.labelcolor": INK, "text.color": INK, "axes.edgecolor": GREY,
    "xtick.color": INK, "ytick.color": INK, "grid.color": GRID,
    "axes.labelsize": 15.2, "axes.labelpad": 7.5, "axes.linewidth": .95,
    "grid.linewidth": .78, "xtick.major.pad": 6., "ytick.major.pad": 6.,
    "xtick.labelsize": 14.2, "ytick.labelsize": 14.2, "legend.fontsize": 14.7,
}
ROOT_REPORT = ROOT / "reports"


def box(x, y, w, h):
    return [x/W, 1-(y+h)/H, w/W, h/H]


def notes():
    src = (ROOT_REPORT/"presentation_zh.md").read_text(encoding="utf-8")
    headings = list(re.finditer(r"^## (\d{2})[ ·].*$", src, re.M))
    out = {}
    for i, match in enumerate(headings):
        stop = headings[i+1].start() if i+1 < len(headings) else len(src)
        section = src[match.end():stop].split("\n## ", 1)[0]
        body = section.strip().split("\n\n")
        out[int(match.group(1))] = tuple(t.strip() for t in body if t and not t.startswith("["))
    if set(out) != set(range(1, len(headings)+1)):
        raise ValueError("numbered notes do not match")
    return out


class Slide:
    """Use points with origin at the top left for the display and Office text."""
    def __init__(self, index, title, desc, *, dark=False):
        self.index = index
        self.title = title
        self.description = desc
        self.bg = DARK if dark else WHITE
        self.figure = Figure(figsize=(W/72, H/72), dpi=144, facecolor=self.bg)
        FigureCanvasAgg(self.figure)
        self.labels = []

    def text(self, x, y, value, size=18, color=INK, *, bold=False, align="left", role="Text"):
        if not value or "\n" in value or "$" in value:
            raise ValueError("slide prose should be one editable line")
        # Fallback DejaVu is wider than Lato. Office uses native Calibri text.
        display_size = size if FAMILY == "Lato" else .88*size
        item = self.figure.text(x/W, 1-y/H, value, fontsize=display_size, color=color,
                                weight="bold" if bold else "normal", ha=align, va="center")
        self.labels.append((item, (value, x, y, size, color, bold, align, role)))

    def body(self, x, y, rows, size=18.3, color=INK, step=25.5):
        for i, row in enumerate(rows):
            self.text(x, y+step*i, row, size, color)

    def rect(self, x, y, w, h, color):
        left, bottom, width, height = box(x, y, w, h)
        self.figure.add_artist(Rectangle((left, bottom), width, height, transform=self.figure.transFigure,
                                        facecolor=color, edgecolor="none", zorder=-1))

    def rule(self, x0, y0, x1, y1, color=GRID, width=1.):
        self.figure.add_artist(Line2D([x0/W, x1/W], [1-y0/H, 1-y1/H], lw=width, color=color,
                                      transform=self.figure.transFigure, solid_capstyle="butt"))

    def head(self, topic, source):
        self.text(44, 31, topic, 14.4, TEAL, bold=True)
        self.text(914, 31, f"{self.index:02d}", 14.4, QUIET, align="right", bold=True)
        self.text(43, 75, self.title, 32., INK, bold=True, role="Headline")
        self.rule(44, 109, 915, 109)
        self.rule(44, 497, 915, 497)
        self.text(44, 516, source, 13.3, QUIET, role="Source")

    def ax(self, x, y, w, h, *, grid=None):
        ax = self.figure.add_axes(box(x, y, w, h))
        if grid:
            ax.grid(axis=grid)
        return ax

    def forest(self, x, y, w, h, names, limits, ticks, label, ref=0):
        ax = self.ax(x, y, w, h, grid="x")
        ax.set(xticks=ticks, xlim=limits, ylim=(len(names)-.5, -.5), xlabel=label)
        ax.set_yticks(range(len(names)), names)
        ax.tick_params(axis="y", length=0, pad=11, labelsize=15.5)
        ax.spines["left"].set_visible(False)
        if ref is not None:
            ax.axvline(ref, lw=1.2, color=QUIET, zorder=1)
        return ax

    def package(self, pdf, paragraphs):
        """Write vector artwork and labels, then isolate the graphics for Office."""
        fig = self.figure
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        native = []
        frames = []
        scale = fig.dpi/72.
        for text, (value, x, y, size, color, bold, align, role) in self.labels:
            extent = text.get_window_extent(renderer)
            room = dict(left=W-x, right=x, center=2*min(x, W-x))[align]
            width = min(1.18*extent.width/scale+5., room-.1)
            if width < extent.width/scale:
                raise ValueError(("label wider than available space", self.index, value))
            for old, prior in frames:
                if old.overlaps(extent):
                    raise ValueError(("overlapping prose", self.index, value, prior))
            frames.append((extent, value))
            native.append(Label(value, x, y, width, size, color, bold, align, role))
        for text in fig.findobj(Text):
            if not text.get_visible() or not text.get_text():
                continue
            rect = text.get_window_extent(renderer)
            if not (0 < rect.x0 < rect.x1 < fig.bbox.width and
                    0 < rect.y0 < rect.y1 < fig.bbox.height):
                raise ValueError(("text outside slide", self.index, text.get_text(), rect.bounds))
        pdf.savefig(fig, dpi=216, facecolor=self.bg)
        for text, _ in self.labels:
            text.set_visible(False)
        data = BytesIO()
        fig.savefig(data, format="png", dpi=192, facecolor=self.bg,
                    metadata={"Software": "ACT public data analysis"})
        page = Page(self.title, tuple(native), data.getvalue(), self.description, paragraphs)
        fig.clear()
        return page


def point(ax, y, bounds, color=TEAL, marker="o", *, open_symbol=False):
    value, lo, hi = bounds
    left, right = ax.get_xlim()
    if not left < lo <= value <= hi < right:
        raise ArithmeticError(("clipped estimate", left, right, bounds))
    ax.errorbar(value, y, xerr=[[value-lo], [hi-value]], color=color, fmt=marker, ms=9.,
                markerfacecolor=WHITE if open_symbol else color, markeredgewidth=1.65,
                elinewidth=2.3, capsize=4.5, zorder=4)


def num(row, scale=1000., places=2, field="value", sign=False):
    val = float(row[field])*scale
    text = f"{val:+,.{places}f}" if sign else f"{val:,.{places}f}"
    return text.replace("-", "−")


def value_error(row, scale=1000., places=2, sign=False):
    return num(row, scale, places, sign=sign)+" ± "+num(row, scale, places, field="se")


def stamp(slide, y, label, x=602):
    slide.text(x, y, label, 15.2, TEAL, bold=True)


def opening(i):
    s = Slide(i, TITLE, "The two circles define the compensated aperture. The plus marks a DESI "
              "galaxy and the cross marks a bright foreground ACT cluster, selected for illustration.",
              dark=True)
    s.text(46, 58, "OBSERVATIONAL COSMOLOGY", 14.7, SEA, bold=True)
    s.rule(46, 96, 494, 96, "#476072")
    s.text(43, 166, "Galaxy stacks on the", 41, WHITE, bold=True, role="Headline")
    s.text(43, 217, "ACT microwave sky", 41, WHITE, bold=True, role="Headline")
    s.body(46, 300, ["How spectroscopic weights, radio cuts", "and pixel phase affect a measurement"],
           21.8, SILVER, 30)
    s.text(46, 426, "DESI DR1   /   ACT–Planck DR6.02", 17.1, WHITE, bold=True)
    s.text(46, 457, "Independent analysis of public survey data", 15.1, SILVER)
    s.text(46, 505, "15 December 2026", 13.3, SILVER)
    ax = s.ax(543, 39, 371, 371)
    cax = s.ax(543, 422, 371, 8)
    field_map(s.figure, ax, cax, font=13.6, ink=INK, cmap="cividis")
    cax.tick_params(colors=SILVER)
    cax.xaxis.label.set_color(WHITE)
    cax.spines["outline"].set_edgecolor(SILVER)
    s.text(728.5, 505, "Selected foreground cluster   •   12′ field", 13.3, SILVER, align="center")
    return s


def aperture(i):
    s = Slide(i, "Subtract the surrounding mean at each galaxy",
              "The mean Compton y in a disk of radius 2.1 arcmin is compared with the mean in "
              "a surrounding annulus of the same nominal area, then averaged at galaxies and randoms.")
    s.head("MEASUREMENT", "ACT–Planck DR6.02   /   DESI DR1   •   The first comparison excludes sites within 10′ of catalogued ACT clusters.")
    ax = s.ax(41, 128, 340, 304)
    ax.set(xlim=(-3.7, 3.7), ylim=(-3.3, 3.3), aspect="equal")
    ax.set_axis_off()
    rr = 2.1*np.sqrt(2.)
    ax.add_patch(Circle((0., 0.), rr, fc="#EFD9C7", ec="none"))
    ax.add_patch(Circle((0., 0.), 2.1, fc=TEAL, ec=WHITE, lw=2.2))
    ax.plot(0, 0, "+", ms=14, color=WHITE, mew=2.2)
    ax.plot([0., 2.1], [0., 0.], lw=1.6, color=WHITE)
    ax.text(1.04, .23, "2.1′", color=WHITE, ha="center", va="bottom", weight="bold", size=16.5)
    ax.text(0., -.98, "Disk   +", color=WHITE, ha="center", va="center", weight="bold", size=18)
    ax.text(0., -2.43, "Annulus   −", color="#6E3517", ha="center", va="center", weight="bold", size=16)
    s.text(211, 457, "Equal nominal areas   •   Outer radius 2.97′", 14.6, QUIET, align="center")
    stamp(s, 145, "The aperture", 417)
    s.body(417, 182, ["Compton y traces electron pressure along the", "line of sight. We subtract the annulus mean",
                      "from the disk mean at each position."], 18.1)
    stamp(s, 288, "The stack", 417)
    s.body(417, 324, ["Average at luminous red galaxies, then subtract", "the mean at survey randoms. The randoms",
                      "sample the survey selection."], 18.1)
    s.text(417, 446, "Which galaxies receive the most weight?", 20., INK, bold=True)
    return s


def parent_level(stat, area="joint", sample="full", pop="difference"):
    return one("lrg_parent_levels", area=area, pop=pop, sample=sample, field="y4", stat=stat)


def parent_fraction(mode):
    row = one("lrg_parent_ratios", target="fractional", sample="full", mode=mode, **PRIMARY)
    if row["kind"] != "bounded":
        raise ValueError("unbounded ratio")
    return row


def levels(i):
    f1, f2 = (parent_fraction(key) for key in ("local_c", "catalogue"))
    delta = one("lrg_parent_test", mode="catalogue", sample="full", **PRIMARY)
    n = int(one("lrg_parent_support", pop="LRG", sample="full")["n"])
    s = Slide(i, f"Catalogue weights raise the stack by {num(f2, 100, 1)}%",
              "Signal above survey randoms rises from 20.50 to 30.82 with locally normalized "
              "completeness and to 33.07 with the catalogue weight, in billionths of y.")
    s.head("SPECTROSCOPIC WEIGHTS", "Weights paper   •   Figure 1 and Table 1   /   Bars show one spatial jackknife error. We bootstrap the paired change.")
    s.text(44, 144, f"{n:,} galaxies   •   0.4 < z < 1.1", 17., INK, bold=True)
    ax = s.forest(160, 175, 355, 214, ["Equal", "Local", "Catalogue"],
                  (14, 39), [15, 20, 25, 30, 35], r"Aperture $y$ above randoms  "+Y_LABEL, ref=None)
    for j, (mode, color, mark) in enumerate((("unit", QUIET, "D"), ("local_c", TEAL, "o"),
                                            ("catalogue", BLUE, "s"))):
        row = parent_level(mode)
        point(ax, j+.07, estimate(row, 1000), color, mark)
        ax.text(float(row["value"])*1000, j-.17, num(row), ha="center", va="bottom",
                color=color, size=15.3, weight="bold", bbox=dict(fc=WHITE, ec="none", pad=.45))
    s.rect(560, 128, 355, 340, PANEL)
    stamp(s, 156, "Change from equal weights", 582)
    s.text(581, 201, value_error(delta, sign=True), 31., INK, bold=True)
    s.text(583, 236, f"Units of {Y} in Compton y", 16., QUIET)
    lo, hi = (num(f2, 100., 1, field=k) for k in ("lo", "hi"))
    s.text(583, 275, f"Rise (95% CI)     {lo}% to {hi}%", 16.7, INK, bold=True)
    s.rule(583, 301, 891, 301, "#ACCACD")
    s.body(583, 333, [f"Local weights give +{num(f1, 100., 1)}%.",
                      "They preserve totals within",
                      "bins of sky position, redshift",
                      "and survey coverage."], 17.5)
    return s


def weights(i):
    support = one("lrg_parent_support", pop="LRG", sample="full")
    h = one("lrg_parent_ratios", target="high_share", sample="full", pop="LRG", mode="local_c", **PRIMARY)
    n, nh = (int(support[k]) for k in ("n", "high"))
    share = num(h, 100, 1)
    s = Slide(i, f"Most of the shift involves {100*nh/n:.1f}% of the galaxies",
              f"Only {nh:,} of {n:,} galaxies have completeness factor C of three or more. "
              f"Class contrasts involving that group account for {share}% of the direct local change at galaxies.")
    s.head("SPECTROSCOPIC WEIGHTS", "Weights paper   •   Section 3   /   The share is measured before random subtraction. The interval is pointwise.")
    stamp(s, 147, "Completeness factor C ≥ 3", 44)
    for j, (tag, value, pct, color) in enumerate([
            ("Share of galaxies", nh/n, f"{100*nh/n:.1f}%", BLUE),
            ("Share of the local shift involving them", float(h["value"]), share+"%", TEAL)]):
        y = 205+j*102
        s.text(44, y, tag, 16.8, INK, bold=True)
        s.text(506, y, pct, 20.8, color, bold=True, align="right")
        s.rect(44, y+23, 462, 23, PANEL)
        s.rect(44, y+23, 462*value, 23, color)
    s.text(44, 403, f"{nh:,} of {n:,} galaxies", 16.6, QUIET)
    limits = [num(h, 100, 1, field=k) for k in ("lo", "hi")]
    s.text(44, 436, f"95% interval for this share     {limits[0]}–{limits[1]}%", 16.6, QUIET)
    s.rule(552, 146, 552, 461)
    stamp(s, 147, "Where the increase comes from", 582)
    s.body(582, 194, ["C counts targets that share an", "assigned fibre location. A single", "spectrum can carry the weight",
                      "of several targets."], 18.)
    s.body(582, 332, ["We compare means within bins", "and add up all contrasts that", "involve a high weight.",
                      "They sum to 9.46 out of 10.77."], 18.)
    return s


def alignment(i):
    restored = parent_level("change_local_c", sample="clusters_kept")
    original = parent_level("change_local_c")
    s = Slide(i, "A foreground cluster can fall inside the aperture",
              "On restoring cluster neighbourhoods the local weighting change rises from 10.32 to "
              "18.17. Close angular pairs that are widely separated in redshift contribute 1.397.")
    s.head("PROJECTION", "Weights paper   •   Table 4   /   The ACT sample uses microwave selection. The example was chosen for its high detection significance.")
    ax = s.ax(56, 132, 274, 274)
    cax = s.ax(56, 416, 274, 7)
    site = field_map(s.figure, ax, cax, font=13., ink=INK, cmap="cividis")
    s.text(354, 177, "+   Galaxy", 16., INK, bold=True)
    s.text(354, 203, f"z = {site['z']:.3f}", 16., QUIET)
    s.text(354, 255, "×   Cluster", 16., INK, bold=True)
    s.text(354, 281, f"z = {site['zc']:.3f}", 16., QUIET)
    s.text(354, 338, "Offset", 16., INK, bold=True)
    s.text(354, 364, f"{site['r']:.2f} arcmin", 16., QUIET)
    s.rule(476, 137, 476, 467)
    stamp(s, 148, "Restoring the excluded neighbourhoods", 506)
    s.body(506, 191, ["With 1,129,415 galaxies, the local change",
                      f"rises from {num(original)} to {num(restored)} in units of {Y}."], 17.8)
    ev = one("lrg_alignment_test", dz="separated", field="y4", **PRIMARY)
    stamp(s, 280, "Pairs within 2.1′ but far apart in redshift", 506)
    s.text(504, 324, num(ev, places=3, sign=True), 34, BLUE, bold=True)
    s.text(632, 327, f"95% interval   {num(ev, places=3, field='lo')} to {num(ev, places=3, field='hi')}", 16.5)
    s.body(506, 380, ["Here |Δz| > 0.1 × (1 + cluster redshift).", "The contribution uses the full sample",
                      "as its denominator."], 17.8)
    return s


def circles(i):
    s = Slide(i, "Extra weight falls closer to cluster centres",
              "At separated redshifts the centred excess is 0.449. Radius contributes 0.302, "
              "variation within radial bins 0.135 and direction at fixed radius 0.012.")
    s.head("PROJECTION", "Weights paper   •   Figure 5   /   Simultaneous 95% intervals. Each site has at least eight valid directions.")
    stamp(s, 148, "Change beyond the increase in alignments", 44)
    ax = s.forest(163, 186, 352, 209, ["Radius", "Within bin", "Direction", "Sum"],
                  (-.15, .82), [0., .2, .4, .6, .8], r"Contribution to $y$  "+Y_LABEL)
    for j, term in enumerate(("radius", "system", "angle", "residual")):
        row = one("lrg_orbit_test", term=term, **PRIMARY)
        color = (TEAL, QUIET, QUIET, INK)[j]
        point(ax, j, estimate(row, 1000, band=JOINT), color, "D" if j == 3 else "o")
    ax.axhline(2.5, color=GRID)
    c = s.ax(656, 125, 176, 159)
    c.set_axis_off()
    c.set(xlim=(-1.35, 1.35), ylim=(-1.2, 1.2), aspect="equal")
    angles = 2*np.pi*(.5+np.arange(16))/16.
    c.add_patch(Circle((0, 0), 1, fc="none", ec=GREY, lw=1.1))
    c.plot(np.cos(angles), np.sin(angles), "o", ms=5.6, mew=1.5, mfc=WHITE, mec=TEAL)
    c.plot(0., 0., "x", color=INK, ms=11, mew=2.4)
    c.plot(1., 0., "s", color=RED, ms=9)
    c.plot([0., .85], [0., 0.], lw=1., c=QUIET, ls="--")
    s.text(741, 299, "Rotate around the same cluster", 17.1, INK, align="center", bold=True)
    s.body(581, 344, ["Keep the angular distance fixed.", "Compare the original aperture with",
                      "16 directions around the circle.", "Direction is consistent with zero."], 17.7)
    return s


def ratio(order, region, model):
    row = one("lrg_amplitude_ratios", pop="difference", model=model, order=order,
              region=region, **PRIMARY)
    if row["kind"] != "bounded":
        raise ValueError("unbounded prediction")
    return row


def calibration(i):
    s = Slide(i, "A pooled prediction hides opposite regional errors",
              "An unscaled prediction is 130.1% of the observation in one region and 67.8% in the "
              "other. Cluster amplitude calibration improves both central estimates.")
    s.head("GEOGRAPHIC TEST", "Weights paper   •   Figure 6   /   Pointwise 95% Fieller intervals. Training and evaluation use disjoint sets of ACT clusters.")
    stamp(s, 143, "Predict the contribution using the other region", 44)
    chart = s.forest(141, 203, 379, 196, ["Region 1", "Region 2", "Pooled"],
                     (46, 157), [60, 80, 100, 120, 140], "Prediction / measurement   [%]", ref=100)
    chart.axvspan(80., 120., color=LIGHT, zorder=0)
    chart.axhline(1.5, color=GRID)
    for j, (scale, label, color, symbol) in enumerate([
            ("score", "Radius and significance", QUIET, "o"),
            ("amplitude", "With amplitude", TEAL, "s")]):
        for n, region in enumerate(("first", "second", "pooled")):
            row = ratio("separated", region, scale)
            point(chart, n+(j-.5)*.32, estimate(row, 100, band=JOINT),
                  color, symbol, open_symbol=(j == 0))
        chart.plot([], [], ls="none", marker=symbol, ms=8, color=color,
                   mfc=WHITE if not j else color, label=label, mew=1.6)
    chart.legend(ncol=2, loc="lower center", bbox_to_anchor=(.44, 1.02), fontsize=14.1,
                 columnspacing=1.15, handlelength=1.2, handletextpad=.4, borderaxespad=0)
    s.rule(563, 142, 563, 464)
    stamp(s, 151, "Before calibration", 590)
    reg = [num(ratio("separated", k, "score"), 100., 1) for k in ("first", "second", "pooled")]
    s.text(589, 195, reg[0]+"%   /   "+reg[1]+"%", 28, INK, bold=True)
    s.text(590, 235, "Pooling gives "+reg[2]+"%.", 18., QUIET)
    stamp(s, 296, "After using ACT amplitudes", 590)
    s.body(590, 339, ["Both predictions move closer.", "The data still cannot establish",
                      "20% accuracy in both regions.", "Calibration uses local ACT data."], 17.7)
    return s


def radio_value(sample, field="ap", stage="D_change"):
    return one("radio_random_profile", sample=sample, field=field, stage=stage,
               radius=2.1, test="main", map="y4")


def radio(i):
    s = Slide(i, "A radio cut shifts the reference signal too",
              "Excluding a nearby radio source raises the galaxy mean by 21.61 and the random "
              "mean by 24.20. Their paired change is −2.58, with a 95% interval including zero.")
    s.head("RADIO SELECTION", "Radio paper   •   Table 1   /   Different matched sample of 693,092 galaxies and 6,862,618 survey randoms. Bars show one spatial error.")
    stamp(s, 148, "Exclude NVSS components within 2.1′", 44)
    a = s.forest(151, 179, 365, 209, ["Galaxies", "Randoms", "Difference"],
                 (-8., 30.), [-5, 0, 5, 10, 15, 20, 25, 30], r"Change in aperture $y$  "+Y_LABEL)
    for j, (sample, color, marker) in enumerate([
            ("galaxy", BLUE, "o"), ("random", RED, "s"), ("residual", INK, "D")]):
        row = radio_value(sample)
        point(a, j+.06, estimate(row, 1000), color, marker)
        x = max(-2., min(24., float(row["value"])*1000))
        a.text(x, j-.13, value_error(row, sign=True), ha="center", va="bottom",
               weight="bold", color=color, size=15., bbox=dict(fc=WHITE, ec="none", pad=.75))
    a.axhline(1.5, lw=.85, color=GRID)
    s.rule(577, 144, 577, 459)
    stamp(s, 148, "What changed at galaxies?", 603)
    for j, name in enumerate(("Inner disk", "Annulus")):
        s.text(603, 204+j*42, name, 17.8, INK)
        s.text(911, 204+j*42, value_error(radio_value("galaxy", ("disk", "annulus")[j])),
               19.2, BLUE, align="right", bold=True)
    s.body(603, 310, ["The disk mean hardly moves.", "Most of the rise comes from", "subtracting a fainter annulus."],
           17.7)
    s.text(603, 425, "The paired 95% interval", 17.1, QUIET)
    lim = one("radio_random_test", sample="residual", stage="D_change")
    s.text(603, 450, f"runs from {num(lim, field='lo95')} to {num(lim, field='hi95')}.", 17.1, QUIET)
    return s


def radii(i):
    s = Slide(i, "The aperture matters at fixed radio selection",
              "The galaxy-minus-random response to a disk cut decreases as the microwave aperture grows. "
              "Each line retains exactly the same sample for its three aperture sizes.")
    s.head("RADIO SELECTION", "Radio paper   •   Figure 3 and Table 2   /   The crossed test uses 677,964 galaxies with common support. Bars show one spatial error.")
    stamp(s, 145, "Radio exclusion radius", 44)
    chart = s.ax(112, 211, 411, 186, grid="y")
    chart.set(xlim=(1.08, 2.52), ylim=(-6.4, 9.2), xticks=[1.2, 2.1, 2.4],
              yticks=[-6, -3, 0, 3, 6, 9], xlabel="Microwave aperture radius [arcmin]",
              ylabel="Paired change  "+Y_LABEL)
    chart.axhline(0., lw=1.2, color=QUIET)
    radii = (1.2, 2.1, 2.4)
    args = dict(case="main", cut="D", layer="y4", field="ap", sample="residual")
    for k, (v, col, shape) in enumerate(zip(radii, [BLUE, TEAL, RED], ["o", "^", "s"], strict=True)):
        data = [one("radio_scales_main", aperture=r, veto=v, **args) for r in radii]
        chart.errorbar(np.array(radii)+(k-1)*.041, [1000*float(t["value"]) for t in data],
                       yerr=[1000*float(t["se"]) for t in data], color=col, marker=shape, lw=2.2,
                       elinewidth=1.65, capsize=3.4, mew=1.5, ms=8, ls=["-", "--", ":"][k], label=f"{v}′")
    chart.legend(loc="lower left", bbox_to_anchor=(0., 1.056), ncol=3,
                 borderaxespad=0., fontsize=15., handlelength=1.35)
    s.rule(562, 141, 562, 462)
    stamp(s, 151, "From 1.2′ to 2.4′", 589)
    r = one("radio_scales_contrast", term="aperture", **args)
    s.text(587, 203, value_error(r), 31, INK, bold=True)
    s.body(589, 247, [f"Paired aperture effect in {Y}.",
                      "Each line keeps the same sites.",
                      "We average the two endpoint",
                      "cuts to get the effect above."], 17.6)
    s.body(589, 391, ["Varying the exclusion radius", "alone gives "+value_error(
        one("radio_scales_contrast", term="veto", **args))+"."], 17.2, QUIET)
    return s


def power(i):
    s = Slide(i, "Low background power can hide a loss of sensitivity",
              "In the northern sample the fitted-to-aperture power ratio on the smoothest map "
              "is 0.00109 before calibration and 31.03 after a trial cutoff at multipole 4,000.")
    s.head("COMPACT SOURCES", "Filter paper   •   Table 1   /   Native ACT backgrounds at displaced radio positions. The sharp angular cutoffs model a compact source.")
    stamp(s, 145, "Northern sample   •   Fit relative to aperture", 44)
    a = s.forest(180, 204, 325, 197, ["Standard y", "Temperature", "One constraint", "Three constraints"],
                 (.00055, 125), [.001, .01, .1, 1, 10, 100], "Background power ratio", ref=1)
    a.set_xscale("log")
    a.set_xticks([.001, .01, .1, 1, 10, 100], ["0.001", "0.01", "0.1", "1", "10", "100"])
    a.minorticks_off()
    a.axhspan(2.54, 3.46, color=PANEL, zorder=0)
    for j, (layer, _, cutoff, *rest) in enumerate(LAYERS):
        row = one("act_filter_band_main", area="north", layer=layer, limit=cutoff, roll=0)
        before, after = float(row["unscaled"]), float(row["ratio"])
        a.plot([before, after], [j-.11, j+.11], c=QUIET, lw=1.4, zorder=2)
        a.plot(before, j-.11, "o", c=QUIET, ms=8., mew=1.7, mfc=WHITE, zorder=3,
               label="Raw" if not j else None)
        a.plot(after, j+.11, "s", c=RED, ms=7.7, zorder=4, label="Calibrated" if not j else None)
    a.legend(loc="lower center", ncol=2, bbox_to_anchor=(.4, 1.04), fontsize=15., borderaxespad=0.)
    s.rect(563, 129, 352, 339, PANEL)
    stamp(s, 156, "Three infrared constraints", 587)
    extreme = one("act_filter_band_main", area="north", layer="triple", limit=4000, roll=0)
    s.text(586, 211, num(extreme, 1., 5, "unscaled")+"   →   "+num(extreme, 1., 2, "ratio"),
           28., RED, bold=True)
    s.body(587, 267, ["Cut off the model beam at", "multipole 4,000. The fit retains", "a mean response of just 0.0033.",
                      "The aperture retains 0.560."], 17.2)
    s.body(587, 397, ["Calibrating to the same signal", "reverses the power comparison."], 17.2, INK)
    return s


def shift(i):
    s = Slide(i, "Moving the pixel grid changes the fitted power",
              "Eight grid shifts at the same sky positions change fitted power strongly, with a small "
              "variation for the aperture. The horizontal coordinate covers one row spacing.")
    s.head("PIXEL PHASE", "Filter paper   •   Table 3   /   Three infrared constraints. Eight shifts at each of 8,052 northern and 7,925 southern sites.")
    stamp(s, 143, "Northern positions   •   Fixed sky", 44)
    chart = s.ax(111, 201, 406, 196, grid="y")
    chart.set(ylim=(.02, 1.98), yticks=[.25, .5, .75, 1., 1.25, 1.5, 1.75],
              xlim=(-.525, .525), xlabel="Row phase [pixels]", ylabel="Relative mean square")
    chart.set_xticks([-.5, -.25, 0., .25, .5], ["−0.5", "−0.25", "0", "0.25", "0.5"])
    for method, c, mark, label in [("matched", RED, "o", "Fit"), ("disk", TEAL, "s", "Aperture")]:
        data = select("act_filter_translate_curve", area="north", case="main", method=method)
        xx, yy = ([float(r[k]) for r in data] for k in ("phase", "relative"))
        chart.plot(xx+[.5], yy+[yy[0]], lw=2.4, ms=8., markevery=list(range(8)),
                   c=c, marker=mark, label=label)
    chart.legend(ncol=2, loc="lower center", bbox_to_anchor=(.48, 1.036), fontsize=15., borderaxespad=0.)
    s.rule(564, 143, 564, 464)
    stamp(s, 150, "Power varying with row phase", 587)
    for j, (area, label) in enumerate((("north", "North"), ("south", "South"))):
        s.text(587, 236+39*j, label, 17.8)
        for k, method in enumerate(("matched", "disk")):
            r = one("act_filter_translate_main", area=area, case="main", method=method, term="fraction")
            x = 775+k*128
            c = RED if k == 0 else TEAL
            if not j:
                s.text(x, 198, ("Fit", "Aperture")[k], 16.5, QUIET, align="right")
            s.text(x, 236+39*j, num(r, 100, 1+k)+"%", 19.4, c, bold=True, align="right")
    s.body(587, 341, ["The fitted normalization changes",
                      "with the sampling grid. This test",
                      "compares estimator outputs on",
                      "one interpolated sky."], 17.7)
    return s


def constrained(i):
    s = Slide(i, "Standard y retains a gain after calibration",
              "With a 5 percent tolerance over a continuous family of cutoffs the upper bound "
              "on calibrated power is below unity for standard y and temperature. It reaches 1.002 "
              "on the smoothest product.")
    s.head("RESPONSE CALIBRATION", "Filter paper   •   Table 4   /   Spatial upper limits include refitting. North and south denote two southern declination ranges.")
    stamp(s, 146, "Upper limit on calibrated power relative to aperture", 44)
    ax = s.forest(187, 203, 339, 195, ["Standard y", "Temperature", "One constraint", "Three constraints"],
                  (.59, 1.059), [.6, .7, .8, .9, 1.], "Upper limit on power ratio", ref=1)
    ax.axvspan(.59, 1., color=PANEL, zorder=0.)
    for k, (area, label, shade, mark) in enumerate((
            ("north", "North", BLUE, "o"), ("south", "South", TEAL, "s"))):
        for j, (layer, *_) in enumerate(LAYERS):
            row = one("act_filter_robust_main", area=area, layer=layer, method="robust")
            x = float(row["upper"])
            ax.plot(x, j+(k-.5)*.315, mark, ms=8.5, color=shade, mew=1.65,
                    mfc=shade if k == 0 else WHITE, label=label if not j else None)
    ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(.42, 1.04), fontsize=15., borderaxespad=0.)
    s.rule(566, 140, 566, 465)
    stamp(s, 151, "Keep the response within 5%", 592)
    s.body(592, 196, ["Require agreement with the", "aperture over a continuous",
                      "range of angular cutoffs.", "A ratio below one favours the fit."], 17.5)
    stamp(s, 330, "Where the test fails", 592)
    s.body(592, 375, ["Double the assumed width and",
                      "the temperature fit loses its gain",
                      "in both regions."], 17.5)
    return s


def summary(i):
    s = Slide(i, "What should accompany a galaxy stack?",
              "Report the effect of galaxy weights, process random positions with the same cuts, "
              "and calibrate signal response over plausible angular bands.", dark=True)
    s.text(45, 39, "OBSERVATIONAL CHECKS", 14.7, SEA, bold=True)
    s.text(43, 94, s.title, 34.2, WHITE, bold=True, role="Headline")
    entries = [
        ("01", "Galaxy weights", "Compare both means on the same sightlines.",
         "Here the catalogue weight raises the stack by 61.3%."),
        ("02", "Radio selection", "Apply each cut to the survey randoms too.",
         "The reference shift here is comparable to the galaxy shift."),
        ("03", "Signal response", "Show the gain after calibrating for angular support.",
         "A very small variance can accompany a vanishing response."),
    ]
    for j, (number, topic, first, second) in enumerate(entries):
        y = 181+j*102
        s.rule(46, y-38, 914, y-38, "#426277")
        s.text(46, y+6, number, 16.8, SEA, bold=True)
        s.text(96, y+5, topic, 21.2, WHITE, bold=True)
        s.text(310, y-6, first, 18.7, WHITE, bold=True)
        s.text(310, y+23, second, 17.2, SILVER)
    s.rule(46, 459, 914, 459, "#426277")
    s.text(46, 494, "github.com/BreevoZ/act-discovery", 16., SEA, bold=True)
    s.text(913, 494, "Independent research manuscripts   •   Not peer reviewed",
           14.2, SILVER, align="right")
    return s


def adversarial(i):
    s = Slide(i, "How many cluster redshifts could change the sign?",
              "A worst-case change uses one redshift per catalogue centre, for all galaxies and "
              "randoms assigned to it. The lower envelope is conditional on the given catalogue.")
    s.head("BACKUP   /   CLUSTER REDSHIFTS", "Weights paper   •   Figure 3   /   These are deterministic minima. No probability is assigned to the adverse choices.")
    stamp(s, 145, "Minimum separated contribution", 44)
    chart = s.ax(112, 203, 390, 193, grid="y")
    ticks = [0, 25, 50, 75, 100, 125]
    chart.axhline(0., color=INK, lw=1.2)
    chart.set_xticks(ticks, [str(v) for v in ticks])
    chart.minorticks_off()
    chart.set(xlim=(-3., 128.), xlabel="Number of redshifts allowed to change",
              ylabel="Contribution  "+Y_LABEL)
    for pop, name, shade, mark in [("all", "Any centre", RED, "o"),
                                   ("photometric", "Photometric only", TEAL, "s")]:
        path = select("lrg_redshift_curve", population=pop, field="y4")
        ks = list(range(126))
        if [int(r["k"]) for r in path[:126]] != ks:
            raise ValueError("coverage of budget grid")
        chart.plot(ks, [float(path[k]["lower"])*1000 for k in ks], markevery=25,
                   ms=8, mew=1.7, mfc=WHITE if mark=="s" else shade, lw=2.2,
                   marker=mark, color=shade, label=name)
    chart.margins(y=.12)
    chart.legend(loc="lower center", bbox_to_anchor=(.48, 1.04), ncol=2,
                 borderaxespad=0., columnspacing=1.1, fontsize=14.7, handlelength=1.45)
    s.rule(560, 139, 560, 461)
    stamp(s, 148, "One new redshift per cluster", 586)
    s.body(586, 195, ["Reclassify every galaxy and", "random position at that centre.",
                      "Keep the sky, weights and", "population sizes fixed."], 17.7)
    data = one("lrg_redshift_stress", population="all", field="y4", model="any")
    crossing = int(data["crossing"])
    if crossing < 1:
        raise ArithmeticError("check sign threshold")
    s.text(586, 347, f"{crossing} centres", 30, RED, bold=True)
    s.body(586, 391, ["can erase the contribution under", "the most adverse reassignment."], 17.5)
    return s


def spectrum(i):
    s = Slide(i, "Does the directional term depend on the map?",
              "Directions are compared at fixed cluster radius. The same positions and valid angles "
              "enter the broad and narrow window comparisons after a common mask.")
    s.head("BACKUP   /   MICROWAVE PRODUCTS", "Weights paper   •   Table 11   /   Each interval is simultaneous within its family of twelve contrasts.")
    stamp(s, 146, "Separated redshifts   •   Three infrared constraints minus standard y", 44)
    estimates = []
    for key in ("native", "matched", "broad", "broad_matched"):
        row = one("lrg_spectral_test", window=key, field="triple_delta", order="separated", **PRIMARY)
        estimates.append(estimate(row, 1000, band=JOINT))
    xmin = min(v[1] for v in estimates)
    xmax = max(v[2] for v in estimates)
    lo = .05*math.floor((min(0., xmin)-.01)/.05)
    hi = .05*math.ceil((max(0., xmax)+.01)/.05)
    delta = .05 if hi-lo < .36 else .1
    ticks = np.arange(math.ceil(lo/delta), math.floor(hi/delta)+1)*delta
    ax = s.forest(193, 187, 330, 211,
                  ["Original 2.1′", "Matched 2.1′", "Broad", "Broad − matched"],
                  (lo, hi), ticks, "Difference in direction term   "+Y_LABEL)
    for j, val in enumerate(estimates):
        point(ax, j, val, (QUIET, TEAL, BLUE, INK)[j], ("D", "o", "s", "D")[j])
    ax.axhline(.5, color=GRID)
    ax.axhline(2.5, color=GRID)
    stamp(s, 194, "One geometry for both windows", 583)
    s.body(583, 239, ["The last three rows keep the", "same valid angles and sites.",
                      "The first uses the original mask."], 17.6)
    s.body(583, 355, ["The maps share channels.", "Changing constraints can change", "both spectra and angular response."], 17.4)
    return s


def xray(i):
    s = Slide(i, "What survives with X-ray selected centres?",
              "Only one of four tests is resolved at eRASS1 clusters outside ACT neighbourhoods. "
              "Both simultaneous intervals for the y contributions include zero.")
    s.head("BACKUP   /   EXTERNAL CATALOGUE", "Weights paper   •   Table 4   /   eRASS1 primary sample beyond the 10′ ACT exclusion. Intervals are joint over four tests.")
    labels = ["Compatible", "Separated"]
    for k, (field, header, scale, limits, ticks, axis) in enumerate((
            ("probability", "Probability shift", 1.e6, (-35, 130), [0, 40, 80, 120], "Change per million"),
            ("y4", "Aperture contribution", 1000., (-.07, .28), [0, .1, .2],
             r"Contribution to $y$   "+Y_LABEL))):
        x = 44+451*k
        stamp(s, 153, header, x)
        ax = s.forest(x+107, 190, 282, 142, labels, limits, ticks, axis)
        for j, dz in enumerate(("compatible", "separated")):
            row = one("lrg_xray_test", sample="outside", field=field, dz=dz, **PRIMARY)
            point(ax, j, estimate(row, scale, band=JOINT), (BLUE, TEAL)[j], ("o", "s")[j])
    s.text(44, 428, "Only the probability change at compatible redshifts excludes zero.", 19., INK, bold=True)
    s.text(44, 462, "The sky area and cluster population differ from those in the ACT comparison.", 17.7, QUIET)
    return s


def boss(i):
    s = Slide(i, "The increase recurs in BOSS CMASS",
              "A different spectroscopic correction also raises the aperture mean. The change "
              "persists after removing DESI matches and subtracting displaced controls.")
    s.head("BACKUP   /   OPTICAL SELECTION", "Weights paper   •   Table 2   /   SDSS-III BOSS DR12 CMASS. Simultaneous 95% intervals for four measurements.")
    stamp(s, 148, "Effect of local close-pair weights", 44)
    rows = ["All centres", "No DESI match", "Displaced", "Centre − displaced"]
    ax = s.forest(203, 182, 307, 221, rows, (-1.65, 10.6),
                  [-1, 0, 2, 4, 6, 8, 10], "Change in aperture mean   "+Y_LABEL)
    for j, sample in enumerate(("all", "unmatched", "offset", "difference")):
        r = one("lrg_boss_test", sample=sample, **PRIMARY)
        point(ax, j, estimate(r, 1000, band=JOINT), (BLUE, BLUE, GREY, TEAL)[j],
              ("o", "o", "s", "D")[j], open_symbol=(j == 1))
    ax.axhline(1.5, color=GRID)
    s.rule(547, 140, 547, 465)
    stamp(s, 149, "A second galaxy catalogue", 573)
    s.body(573, 190, ["272,632 galaxies outside the", "ACT cluster cut. Exclude matches",
                      "within 2″ of a DESI red galaxy."], 17.5)
    stamp(s, 297, "A control on the same sky", 573)
    s.body(573, 339, ["For 131,182 unmatched objects,", "both 12′ offsets pass the masks.",
                      "Subtract their mean using the", "same weights as at the centre."], 17.5)
    s.text(44, 470, "The two surveys share the ACT sky. BOSS uses a different rule for missing neighbours.", 15.7, QUIET)
    return s


def hiding(i):
    info = pair_data()
    s = Slide(i, "When does counting a neighbour twice help?",
              "Hide one member in each of 8,633 observed pairs. Equal chances make doubling "
              "unbiased. Preferential retention can reverse the ranking in absolute bias.")
    s.head("BACKUP   /   KNOWN GALAXY MEAN", "Weights paper   •   Appendix E and Figure 7   /   Controlled loss of observed objects. The real retention probabilities are unknown.")
    stamp(s, 146, "Bias on the measured sky", 45)
    ax = s.ax(111, 207, 383, 193, grid="y")
    q = 50.*(1. + float(info["rho_critical"]))
    p = np.linspace(.4, .6, 201)
    v, w = pair_response(p, info)
    for nums, label, col, shape, ls in [(v, "Equal", BLUE, "o", "-"),
                                         (w, "Doubled", RED, "s", "--")]:
        ax.plot(p*100, abs(nums), ls=ls, color=col, lw=2.4, ms=8., marker=shape,
                mfc=WHITE if col == RED else col, mew=1.6, label=label, markevery=50)
    ax.set(xlim=(39.3, 60.7), ylim=(-.3, 6.75), xticks=[40, 45, 50, 55, 60],
           yticks=[0, 2, 4, 6], ylabel="Absolute bias   "+Y_LABEL,
           xlabel="Higher aperture value retained (%)")
    ax.axvline(q, lw=1.2, color=GREY, zorder=0.)
    ax.text(q+.45, 6.48, f"{q:.1f}%", color=QUIET, va="top", size=14.3,
            bbox=dict(fc=WHITE, ec="none", pad=.6))
    ax.legend(ncol=2, loc="lower center", bbox_to_anchor=(.5, 1.04), borderaxespad=0.)
    s.rule(548, 140, 548, 465)
    stamp(s, 150, f"Hide one galaxy in each of {int(info['pairs']):,} pairs", 575)
    s.body(575, 192, ["With a fair coin, doubling the", "survivor recovers the known", "mean in expectation."], 17.5)
    s.text(573, 300, num(info, field="rmse_equal")+"  →  "+num(info, field="rmse_double"), 30., TEAL, bold=True)
    s.text(575, 335, "Root mean square error   ["+Y+"]", 15.6, QUIET)
    s.body(575, 399, ["Preferentially keeping higher", "readings can reverse the ranking."], 17.5)
    return s


def lensing(i):
    s = Slide(i, "Lensing also changes on the same sightlines",
              "With common angular weights, standard y and the minimum-variance ACT lensing "
              "map both respond to galaxy weights. Curl and frequency difference include zero.")
    s.head("BACKUP   /   CMB LENSING", "Weights paper   •   Table 7   /   260,847 matched sightlines. Eight of nine fields shown with joint 95% intervals.")
    groups = [
        (["Standard", "One constraint", "Three constraints"],
         ["y4_broad", "cib4_broad", "triple_broad"], (-1, 20), [0, 5, 10, 15, 20],
         "Change in Compton y   "+Y_LABEL, "Microwave maps"),
        (["Combined", "Temperature", "Polarization", "Curl", "Freq. difference"],
         ["k_mv", "k_tt", "k_pol", "k_curl", "k_diff"], (-2.15, 3.45), [-2, -1, 0, 1, 2, 3],
         r"Change in reconstruction   [$10^{-3}$]", "ACT lensing and controls")]
    for k, (names, fields, limits, ticks, label, title) in enumerate(groups):
        stamp(s, 151, title, 45+459*k)
        ax = s.forest(211+415*k, 182, 247+39*k, 163, names, limits, ticks, label)
        for j, name in enumerate(fields):
            r = one("tail_composition_total", sample="cap", area="joint",
                    metric="direct", field=name, **PRIMARY)
            point(ax, j, estimate(r, 1000, band=JOINT), (TEAL if k else BLUE) if j < 3 else GREY,
                  "s" if k else "o", open_symbol=j >= 3)
    s.text(44, 431, "Both measurements use the same compensated 15′ filter.", 19., INK, bold=True)
    s.text(44, 465, "Both increase. The data have little power to test proportionality across weight classes.", 15.5, QUIET)
    return s


def evidence(i):
    s = Slide(i, "How to read the uncertainties",
              "The analyses preserve joint spatial variation by using common resamples, "
              "with separate families for predictions and their possible explanations.")
    s.head("BACKUP   /   METHODS AND CREDIT", "Data releases, study protocols, tables and analysis code   •   github.com/BreevoZ/act-discovery")
    for j, (topic, line1, line2) in enumerate((
            ("Spatial errors", "Resample sky regions jointly across catalogues and maps.",
             "The main weight comparisons use 19,999 paired draws."),
            ("Multiple tests", "Simultaneous limits apply to each stated family.",
             "Later tests followed inspection of earlier measurements."),
            ("Physical scope", "Foregrounds and angular response can both affect y.",
             "These tests do not measure the signal of missed targets."))):
        y = 151+j*90
        s.text(45, y+12, topic, 18.3, TEAL, bold=True)
        s.text(258, y, line1, 18.3, INK)
        s.text(258, y+29, line2, 17.2, QUIET)
    s.rule(44, 393, 915, 393)
    s.text(45, 421, "ACT, Planck, DESI, SDSS, NVSS, SUMSS, RACS and eRASS1   •   LAMBDA, HEASARC and CASDA", 15.2, INK)
    s.text(45, 457, "OpenAI Codex contributed to the analysis, code, validation, figures and manuscripts.", 15.3, QUIET)
    return s


SLIDES = (opening, aperture, levels, weights, alignment, circles, calibration, radio, radii,
          power, shift, constrained, summary, adversarial, spectrum, xray, boss, hiding, lensing, evidence)


def run():
    paragraphs = notes()
    if len(paragraphs) != len(SLIDES):
        raise ValueError("speaker notes must match the slide count")
    pages = []
    output = BytesIO()
    meta = dict(Title=TITLE, Subject="ACT and DESI measurements and methodological tests",
                Creator="Public survey data analysis", CreationDate=None, ModDate=None)
    with rc_context(TALK_STYLE), PdfPages(output, metadata=meta) as pdf:
        for number, draw in enumerate(SLIDES, 1):
            slide = draw(number)
            print(f"{number:2}  {slide.title}", flush=True)
            pages.append(slide.package(pdf, paragraphs[number]))
    pdf, pptx = output.getvalue(), presentation(TITLE, pages)
    if not pdf.rstrip().endswith(b"%%EOF"):
        raise ValueError("invalid PDF")
    for name, data in [("act_talk.pdf", pdf), ("act_talk.pptx", pptx)]:
        with staging(ROOT_REPORT/name) as dest:
            os.fchmod(dest.fileno(), 0o644)
            dest.write(data)
        print(name, len(data))


if __name__ == "__main__":
    run()
