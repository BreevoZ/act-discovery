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


def test_bounded_filter_table():
    rows = []
    for layer, name in (("y4", "$y$"), ("tsznull", "$T$"),
                        ("cib4", r"$\single$"), ("triple", r"$\triple$")):
        for area in AREAS:
            meta = dict(area=area, layer=layer)
            free, scaled, fit = [select("act_filter_robust_main", **meta, method=key)
                                 for key in ("free", "scale", "robust")]
            width = [select("act_filter_robust_signal", **meta, method="robust", case="width", value=k)
                     for k in (1, 2)]
            rows.append([area.title(), name, fmt(free, "ratio", 5 if layer=="triple" else 3),
                         fmt(scaled, "ratio", 3), *[fmt(fit, k, 3) for k in ("ratio", "conservative", "upper")],
                         *[fmt(x, "ratio", 3) for x in width]])
    check_table("act_filter_paper", "bounded", rows)


def test_stack_filter_table():
    rows = []
    for layer, name in (("y4", "$y$"), ("tsznull", "$T$")):
        for area in AREAS:
            meta = dict(area=area, layer=layer)
            six = select("act_filter_stack_main", case="main", **meta)
            broad = select("act_filter_tail_sharp", **meta)
            with (papers.ROOT / "results" / "act_filter_stack_delete.csv").open(newline="") as stream:
                refits = [float(r["worst"]) for r in DictReader(stream)
                          if r["area"] == area and r["layer"] == layer]
            assert len(refits) == (95 if area == "north" else 104)
            rows.append([area.title(), name, fmt(six, "independent", 4), fmt(six, "bound", 4),
                         f"{max(refits):.4f}", fmt(broad, "ratio", 4), broad["start"]+"--"+broad["end"]])
    check_table("act_filter_paper", "stack", rows)


def test_radio_paper():
    def pm(rec, n=2):
        return "$" + fmt(rec, "value", n, 1000) + r"\pm" + fmt(rec, "se", n, 1000) + "$"

    def number(rec, n):
        return "$" + fmt(rec, "value", n, 1000) + "$"

    rows = []
    for name, step in zip(("Disk", "Annulus", "Joint", "Disk less annulus"),
                          ("D_change", "A_change", "joint_change", "exchange"), strict=True):
        rows.append([name, *[pm(select("radio_random_profile", test="main", radius=2.1, sample=sample,
                                       stage=step, map="y4", field="ap"))
                             for sample in ("galaxy", "random", "residual")]])
    check_table("radio_veto_paper", "paired", rows)
    rows = []
    for label, sample, stage in [("Random, disk", "random", "D_change"),
                                 ("Random, annulus", "random", "A_change"),
                                 ("Random, joint", "random", "joint_change"),
                                 ("Paired, disk", "residual", "D_change"),
                                 ("Paired, annulus", "residual", "A_change"),
                                 ("Random, disk less annulus in $T$", "random", "exchange")]:
        t = select("radio_random_test", sample=sample, stage=stage)
        a, b = [fmt(t, k, 2, 1000) for k in ("lo95", "hi95")]
        rows.append([label, number(t, 2), f"$[{a},{b}]$", fmt(t, "holm", 5 if float(t["holm"]) < .001 else 3)])
    check_table("radio_veto_paper", "tests", rows)
    rows = []
    for label, name in [("Galaxies", "galaxy"), ("Randoms", "random"), ("Paired", "residual")]:
        rows.append([label, *[pm(select("radio_scales_contrast", case="main", sample=name,
                                        cut="D", layer="y4", field="ap", term=term))
                              for term in ("aperture", "veto", "interaction", "total")]])
    check_table("radio_veto_paper", "scales", rows)
    rows = []
    for name, area in [("SUMSS south", "south"), ("NVSS north", "north"), ("Cluster neighbours", None)]:
        for label, region in [("Disk", "D"), ("Annulus", "A"), ("Joint", "joint")]:
            meta = dict(radius=2.1, map="y4", region=region)
            if area:
                if region == "joint":
                    continue
                entries = [select("radio_count_series", area=area, rate=1, term=key, **meta)
                           for key in ("delta", "term1", "res1")]
                dp = 3
            else:
                entries = [select("radio_count_galaxy", sample="inside", kind="pooled", term=key, **meta)
                           for key in ("delta", "linear", "res1")]
                dp = 1
            rows.append([name, label, number(entries[0], dp), number(entries[1], dp), pm(entries[2], dp)])
    check_table("radio_veto_paper", "counts", rows)


def test_symmetric_cluster_table():
    rows = []
    for name, group in [("ACT, full area", "act"), ("ACT or X-ray, west", "west_both")]:
        for symbol, effect in [("$X$", "center"), ("$P$", "aperture")]:
            r = select("radio_symmetric_test", area=group, term=effect, width=6, offset=0)
            est = "$" + fmt(r, "value", 2, 1000) + r"\pm" + fmt(r, "se", 2, 1000) + "$"
            limits = "$[" + fmt(r, "lo", 2, 1000) + "," + fmt(r, "hi", 2, 1000) + "]$"
            rows.append([name, symbol, est, limits, fmt(r, "holm", 5)])
    check_table("radio_veto_paper", "symmetric", rows)

def test_radio_transfer_table():
    rows = []
    for term in ["C", "H", "P", "X60", "X126"]:
        r = select("radio_transport_test", model="fine", width=6, offset=0, term=term)
        symbol = "X_{" + term[1:] + "}" if term.startswith("X") else term
        forecast = "$" + fmt(r, "predicted", 2, 1000) + r"\pm" + fmt(r, "forecast_se", 2, 1000) + "$"
        err = "$" + fmt(r, "error", 2, 1000) + r"\pm" + fmt(r, "se", 2, 1000) + "$"
        limits = "$[" + fmt(r, "lo", 2, 1000) + "," + fmt(r, "hi", 2, 1000) + "]$"
        rows.append(["$" + symbol + "$", "$" + fmt(r, "observed", 2, 1000) + "$", forecast, err, limits])
    check_table("radio_veto_paper", "transport", rows)


def test_radio_marked_claims():
    src = (papers.ROOT / "reports/radio_veto_paper.tex").read_text()
    paragraph = src.split(r"\label{sec:forecast}")[1]
    for term in ["X60", "X126"]:
        for contrast in ["error", "change"]:
            r = select("radio_marks_test", model="joint", width=6, offset=0, term=term, contrast=contrast)
            assert "$[" + fmt(r, "lo", 2, 1000) + "," + fmt(r, "hi", 2, 1000) + "]$" in paragraph
            value = fmt(r, "value", 2, 1000)
            assert (value if contrast == "error" else value.removeprefix("-")) in paragraph
    r = select("radio_marks_test", model="joint", width=6, offset=0, term="X126", contrast="error")
    abstract = src.split(r"\end{summary}")[0]
    for item in ["predicted", "measured", "value", "se"]:
        assert fmt(r, item, 2, 1000) in abstract
