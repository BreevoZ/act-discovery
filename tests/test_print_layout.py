"""The print editions must remain legible without colour or a live display."""
from io import BytesIO
import re
from shutil import which
import subprocess

import numpy as np
from PIL import Image
import pytest

from actx import paper_figures as plots, paper_filter, paper_radio, paper_weights, papers


def source_pages(base):
    return re.split(r"^\\newpage\b", base.with_suffix(".tex").read_text(), flags=re.M)


def test_layout_rejects_conflicting_labels():
    fig = plots.canvas()
    plots.key(fig, .1, .8, "Response", plots.INK, line="--")
    note = fig.text(.14, .8, "Control", va="center")
    with pytest.raises(ValueError, match="overlapping labels"):
        plots.validate(fig)
    note.set_position((.99, .8))
    with pytest.raises(ValueError, match="outside figure"):
        plots.validate(fig)


def test_print_series(monkeypatch):
    # Check newly rendered figures in memory, without replacing the distribution.
    rendered = []

    def inspect(fig, name, title):
        plots.validate(fig)
        rgb = np.asarray(fig.canvas.buffer_rgba())[:, :, :3]
        assert np.all(rgb == rgb[:, :, :1]), name
        rendered.append(name)
        fig.clear()

    for module in (paper_filter, paper_radio, paper_weights):
        monkeypatch.setattr(module, "save", inspect)
    plots.run()
    files = sorted(p.stem for p in (papers.ROOT / "figures").glob("paper_*.pdf"))
    assert sorted("paper_" + name for name in rendered) == files


@pytest.mark.skipif(which("pdftoppm") is None, reason="requires Poppler")
@pytest.mark.parametrize("title", papers.TITLES)
def test_printed_pages(title):
    # Check the distributed PDFs too. The TeX layer controls links and headers.
    base = papers.ROOT / "reports" / title
    count = len(source_pages(base))
    for page in range(1, count+1):
        data = subprocess.check_output([
            "pdftoppm", "-r", "72", "-singlefile", "-f", str(page), "-l", str(page),
            str(base.with_suffix(".pdf")),
        ], timeout=20)
        with Image.open(BytesIO(data)) as image:
            rgb = np.asarray(image.convert("RGB"))
        assert np.all(rgb == rgb[:, :, :1]), (title, page)
        rows, cols = np.where(rgb[:, :, 0] < 240)
        # Leave at least half an inch clear, including the page numbers.
        height, width = rgb.shape[:2]
        assert min(rows.min(), height-1-rows.max(), cols.min(), width-1-cols.max()) >= 36, (
            title, page)


@pytest.mark.skipif(which("pdftotext") is None, reason="requires Poppler")
@pytest.mark.parametrize("title", papers.TITLES)
def test_measurement_line_breaks(title):
    base = papers.ROOT / "reports" / title
    pages = source_pages(base)
    text = subprocess.check_output(["pdftotext", "-layout", str(base.with_suffix(".pdf")), "-"],
                                   text=True, timeout=20)
    output = text.rstrip().split("\f")
    assert len(output) == len(pages)
    for index, (source, rendered) in enumerate(zip(pages, output), 1):
        assert not re.search(r"\d[ \t]*±[ \t]*$", rendered, re.M), (title, index)
        for a, b in re.findall(r"\\numericfraction\{(\d+)\}\{(\d+)\}", source):
            assert f"{a}/{b}" in rendered, (title, index)


@pytest.mark.skipif(which("pdfinfo") is None, reason="requires Poppler")
@pytest.mark.parametrize("title", papers.TITLES)
def test_navigation_destinations(title):
    base = papers.ROOT / "reports" / title
    pages = source_pages(base)
    output = subprocess.check_output(["pdfinfo", "-dests", str(base.with_suffix(".pdf"))],
                                     text=True, timeout=20)
    destinations = {name: int(page) for page, name in re.findall(
        r'^\s*(\d+) \[.*\] "([^"]+)"', output, re.M)}
    assert destinations["abstract.1"] == 1
    figure = 0
    for index, source in enumerate(pages, 1):
        for name in re.findall(r"\\backsection\{(\w+)\}", source):
            assert destinations[name + ".1"] == index
        for _ in range(source.count(r"\fig{")):
            figure += 1
            assert destinations[f"figure.caption.{figure}"] == index
        if r"\paperrefs" in source:
            assert destinations["references.1"] == index
