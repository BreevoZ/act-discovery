from csv import DictReader

import pytest
from actx import papers


def test_named_titles_only():
    with pytest.raises(ValueError, match="Unknown paper"):
        papers.build("../examples/example")


def test_clean_typesetting():
    papers.validate_log("Output written on a.pdf (8 pages).\n")
    for line in (r"Overfull \hbox (2pt too wide)", r"Overfull \vbox",
                 "LaTeX Warning: Reference missing", "Missing character: x",
                 "Package hyperref Warning: Token", "pdfTeX warning (ext4): destination"):
        with pytest.raises(ValueError):
            papers.validate_log(line)



def select(stem, **query):
    with (papers.ROOT / "results" / (stem + ".csv")).open(newline="") as stream:
        data = [r for r in DictReader(stream) if all(r[k] == str(v) for k, v in query.items())]
    assert len(data) == 1, (stem, query)
    return data[0]


def check_table(title, label, rows):
    tex = (papers.ROOT / "reports" / (title + ".tex")).read_text()
    table = tex.split(r"\label{tab:" + label + "}", 1)[1].split(r"\bottomrule", 1)[0]
    printed = [line.strip().removesuffix(r"\\") for line in table.splitlines() if " & " in line]
    assert printed[1:] == [" & ".join(r) for r in rows]


def fmt(row, col, digits, factor=1):
    return f"{float(row[col]) * factor:.{digits}f}"


def interval(row, col, digits, factor=1, lo="low", hi="high"):
    x, a, b = (fmt(row, key, digits, factor) for key in (col, lo, hi))
    return f"{x} [{a}, {b}]"


AREAS = ("north", "south")


def test_filter_paper():
    gains, cosine, trans = [], [], []
    for layer, name, limit in (("y4", "$y$", 17000), ("tsznull", "$T$", 17000),
                               ("cib4", r"$\single$", 11000), ("triple", r"$\triple$", 4000)):
        triple = layer == "triple"
        for area in AREAS:
            query = dict(area=area, layer=layer, limit=limit, roll=0)
            row = select("act_filter_band_main", **query)
            signed = select("act_filter_signed", **query)
            gains.append([area.title(), name, f"{limit:,}", fmt(row, "unscaled", 5 if triple else 3),
                          fmt(row, "response", 4 if triple else 3), fmt(row, "reference", 3),
                          interval(row, "ratio", 2 if triple else 3), fmt(signed, "value", 3)])
    for area in AREAS:
        a = select("act_filter_alias_main", area=area, layer="triple", taper=0, mode=1)
        cosine.append([area.title(), "$" + fmt(a, "rhs", 6) + "$", fmt(a, "gram", 6),
                       fmt(a, "predicted", 6), fmt(a, "actual", 6), fmt(a, "relative", 3, 100) + r"\%"])
    for method, name, fit in (("matched", "Fitted", True), ("disk", "Aperture", False)):
        for area in AREAS:
            rows = [select("act_filter_translate_main", area=area, method=method, term=t, case="main")
                    for t in ("fraction", "cos_share", "response", "snr", "snr_mean")]
            dp = 3 if fit else 4
            trans.append([area.title(), name, interval(rows[0], "value", dp), fmt(rows[1], "value", dp),
                          *[fmt(x, "value", 5) for x in rows[2:]]])
    for key, expected in (("gain", gains), ("alias", cosine), ("trans", trans)):
        check_table("act_filter_paper", key, expected)
