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

INK = "#142D43"
GREY = "#566D7C"
BLUE = "#08689E"
TEAL = "#007565"
RED = "#BA451A"
PLUM = "#785192"
GRID = "#D2DDE3"
LIGHT = "#E5F2F0"
WIDTH = 158 / 25.4
Y = r"[$10^{-9}$]"
STYLE = {
    "font.family": "DejaVu Sans", "font.size": 9.0, "font.weight": "regular",
    "mathtext.fontset": "dejavusans", "axes.labelsize": 9.0,
    "axes.labelcolor": INK, "axes.labelpad": 4, "axes.linewidth": .7,
    "text.color": INK, "axes.edgecolor": GREY, "axes.spines.top": False,
    "axes.spines.right": False, "xtick.color": INK, "ytick.color": INK,
    "xtick.labelsize": 8.3, "ytick.labelsize": 8.3, "xtick.major.size": 2.5,
    "ytick.major.size": 2.5, "xtick.major.pad": 3.3, "ytick.major.pad": 3.3,
    "legend.frameon": False, "legend.fontsize": 8.1,
    "grid.linewidth": .55, "grid.color": GRID, "axes.axisbelow": True,
    "pdf.fonttype": 42, "pdf.compression": 9, "savefig.bbox": None,
    "figure.autolayout": False, "figure.constrained_layout.use": False,
    "path.simplify": False, "lines.solid_capstyle": "round",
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
    fig.text(x, y, title, va="top", ha="left", size=9.6, weight="bold")


def key(fig, x, y, label, color, marker="o", *, line=False, hollow=False):
    """A short legend entry with a redundant shape code for greyscale printing."""
    handle = Line2D([x+.002, x+.013, x+.024], [y]*3, marker=marker, markevery=[1],
                    ms=4.1, mfc="white" if hollow else color, mec=color, mew=1.,
                    lw=1.4 if line else 0, color=color, transform=fig.transFigure)
    fig.add_artist(handle)
    fig.text(x+.033, y, label, size=8.2, ha="left", va="center")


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


def interval(ax, pos, limits, color=BLUE, marker="o", *, hollow=False):
    x, lo, hi = limits
    left, right = ax.get_xlim()
    if not left < lo <= x <= hi < right:
        raise ValueError(("interval outside plot", limits, (left, right)))
    ax.errorbar(x, pos, xerr=[[x-lo], [hi-x]], fmt=marker, ms=4.5, color=color,
                markerfacecolor="white" if hollow else color,
                markeredgewidth=1., capsize=2.2, elinewidth=1.15, zorder=4)


def validate(fig):
    """Check text against the page boundary, including labels outside axes."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    page = fig.bbox
    for item in fig.findobj(Text):
        if not item.get_visible() or not item.get_text():
            continue
        box = item.get_window_extent(renderer)
        if not (box.x0 > 0 and box.x1 < page.width and box.y0 > 0 and box.y1 < page.height):
            raise ValueError(("text outside figure", item.get_text(), box.bounds, page.bounds))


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
