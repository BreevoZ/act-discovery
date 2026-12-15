"""Print-sized vector figures from the published summary tables.

Run with the project environment and disk guard. No raw maps, network or TeX
are used. Coordinates passed to the layout helpers are in figure fractions.
"""
import argparse
from csv import DictReader
from functools import lru_cache
import math
import os
import re

from matplotlib import rc_context
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.text import Text

from .compact import ROOT, staging

# Projected slides have their own palette. Only rendering defaults are shared.
BASE_STYLE = {
    "font.weight": "regular", "axes.spines.top": False, "axes.spines.right": False,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.axisbelow": True,
    "legend.frameon": False, "pdf.fonttype": 42, "pdf.compression": 9,
    "savefig.bbox": None, "figure.autolayout": False, "figure.constrained_layout.use": False,
    "path.simplify": False, "lines.solid_capstyle": "round",
}

INK = "#141414"
GREY = "#595959"
GRID = "#DBDBDB"
LIGHT = "#EEEEEE"
WIDTH = 158 / 25.4
Y = r"[$10^{-9}$]"
STYLE = {
    **BASE_STYLE, "font.family": "STIXGeneral", "font.size": 10.25,
    "mathtext.fontset": "stix", "axes.labelsize": 10.25,
    "axes.labelcolor": INK, "axes.labelpad": 3.5, "axes.linewidth": .6,
    "text.color": INK, "axes.edgecolor": GREY, "xtick.color": INK, "ytick.color": INK,
    "xtick.labelsize": 9.5, "ytick.labelsize": 9.5, "xtick.major.pad": 3., "ytick.major.pad": 3.,
    "legend.fontsize": 9.5, "grid.linewidth": .42, "grid.color": GRID,
}


@lru_cache(maxsize=12)
def rows(name):
    """Read only a named result file, retaining the precision of each column."""
    if not re.fullmatch(r"[a-z][a-z0-9_]*", name):
        raise ValueError("Invalid result name")
    with (ROOT / "results" / (name + ".csv")).open(newline="", encoding="utf-8") as source:
        return tuple(DictReader(source))


def select(name, **query):
    return [r for r in rows(name) if all(r[k] == str(v) for k, v in query.items())]


def one(name, **query):
    group = select(name, **query)
    if len(group) != 1:
        raise ValueError((name, query, len(group)))
    return group[0]


def estimate(row, scale=1., *, value="value", band="se"):
    """Return centre, lower and upper limits, never silently clip an interval."""
    x = float(row[value])
    if isinstance(band, tuple):
        lo, hi = (float(row[f]) for f in band)
    else:
        se = float(row[band])
        lo, hi = x-se, x+se
    if not (math.isfinite(lo) and math.isfinite(hi) and lo <= x <= hi and scale > 0):
        raise ValueError(("invalid interval", row))
    return x*scale, lo*scale, hi*scale


def canvas(height=2.52):
    figure = Figure(figsize=(WIDTH, height), dpi=144, facecolor="white")
    FigureCanvasAgg(figure)
    return figure


def heading(fig, x, title, y=.985):
    fig.text(x, y, title, va="top", ha="left", size=11.2)


def key(fig, x, y, label, color, marker="o", *, line=None, hollow=False):
    """Match the marker fill and dash pattern of the printed series."""
    length = .034 if line else .016
    points = [x, x+length/2, x+length] if line else [x+length/2]
    handle = Line2D(points, [y]*len(points), marker=marker, markevery=[len(points)//2],
                    ms=4.2, mfc="white" if hollow else color, mec=color, mew=.85,
                    lw=1.05, ls=line or "none", color=color, transform=fig.transFigure)
    fig.add_artist(handle)
    fig.text(x+length+.01, y, label, size=9.5, ha="left", va="center")


def axes(fig, left, right, bottom=.225, top=.755, grid="y"):
    ax = fig.add_axes([left, bottom, right-left, top-bottom])
    if grid:
        ax.grid(axis=grid)
    return ax


def forest(fig, left, right, labels, limits, ticks, xlabel, *, ref=0, bottom=.225, top=.755):
    ax = axes(fig, left, right, bottom, top, "x")
    ax.set_xticks(ticks)
    ax.set_xlim(*limits)
    ax.set_xlabel(xlabel)
    ax.set_yticks(range(len(labels)), labels)
    ax.set_ylim(len(labels)-.5, -.5)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.spines["left"].set_visible(False)
    if ref is not None:
        ax.axvline(ref, lw=.85, color=GREY, zorder=1)
    return ax


def interval(ax, pos, limits, color=INK, marker="o", *, hollow=False):
    x, lo, hi = limits
    left, right = ax.get_xlim()
    if not left < lo <= x <= hi < right:
        raise ValueError(("interval outside plot", limits, (left, right)))
    ax.errorbar(x, pos, xerr=[[x-lo], [hi-x]], fmt=marker, ms=4.5, color=color,
                markerfacecolor="white" if hollow else color,
                markeredgewidth=.85, capsize=2.3, elinewidth=1.0, zorder=4)


def validate(fig):
    """Check the printed labels and legend symbols in the final coordinates."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    page = fig.bbox
    # Locators often generate one extra tick on either side of the visible range.
    hidden = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if not ax.axison or not axis.get_visible():
                hidden.update(axis.findobj(Text))
                continue
            lo, hi = sorted(axis.get_view_interval())
            for tick in [*axis.get_major_ticks(), *axis.get_minor_ticks()]:
                if not tick.get_visible() or not lo <= tick.get_loc() <= hi:
                    hidden.update((tick.label1, tick.label2))
    boxes = []
    for item in [*fig.findobj(Text), *fig.artists]:
        if item in hidden or not item.get_visible():
            continue
        label = item.get_text() if isinstance(item, Text) else "legend symbol"
        if not label:
            continue
        box = item.get_window_extent(renderer)
        if not (box.x0 > 0 and box.x1 < page.width and box.y0 > 0 and box.y1 < page.height):
            raise ValueError(("outside figure", label, box.bounds, page.bounds))
        for previous, other in boxes:
            if box.fully_overlaps(other):
                raise ValueError(("overlapping labels", previous, label))
        boxes.append((label, box))


def save(fig, name, title):
    validate(fig)
    meta = dict(Title=title, Creator="ACT public data analysis", CreationDate=None, ModDate=None)
    path = ROOT / "figures" / ("paper_" + name + ".pdf")
    with staging(path) as dest:
        os.fchmod(dest.fileno(), 0o644)
        fig.savefig(dest, format="pdf", metadata=meta, dpi=300, facecolor="white")
    print(path.name, path.stat().st_size)
    if name == "weight":
        # The repository landing page uses exactly the same drawing as Fig. 1.
        with staging(path.with_suffix(".png")) as dest:
            os.fchmod(dest.fileno(), 0o644)
            fig.savefig(dest, format="png", dpi=240, facecolor="white",
                        metadata={"Title": title})
    fig.clear()


def run(group="all"):
    from . import paper_filter, paper_radio, paper_weights

    tasks = {"filter": paper_filter.run, "radio": paper_radio.run, "weights": paper_weights.run}
    if group not in (*tasks, "all"):
        raise ValueError("Unknown manuscript")
    with rc_context(STYLE):
        for name, render in tasks.items():
            if group in (name, "all"):
                render()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=("filter", "radio", "weights", "all"), nargs="?", default="all")
    run(parser.parse_args().group)
