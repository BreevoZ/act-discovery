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


CM = "completeness_paper"
PRIMARY_GRID = dict(width=6, offset=0)


def limit_cm(row, digits=2, factor=1000, field="value"):
    return "$" + interval(row, field, digits, factor, "lo", "hi").replace(" [", r"\,[") + "$"


def test_local_completeness_support():
    rows = []
    for key, label in zip("AER", ("LRGs (A)", "ELGs (E)", "Randoms (R)")):
        r = select("radio_completeness_support", pop=key, weights="comp")
        counts = [f"{int(r[k]):,}" for k in ("n", "strata", "singleton", "varying")]
        rows.append([label] + counts + [fmt(r, "moved", 2, 100) + r"\%"])
    check_table(CM, "support", rows)


def test_local_completeness_levels():
    rows = []
    for veto, keys in [("None", ("initial", "weighted", "change")),
                       (r"$126\arcsec$", ("clean_unit", "clean_weighted", "clean_change"))]:
        for pop in ("A", "R", "A-R", "E-R"):
            row = [veto, pop.replace("-", "$-$")]
            for key in keys:
                r = select("radio_completeness_levels", weights="comp", area="joint",
                           radius=126, contrast=pop, metric=key)
                row.append("$" + fmt(r, "value", 2, 1000) + r"\pm" + fmt(r, "se", 2, 1000) + "$")
            rows.append(row)
    check_table(CM, "levels", rows)


def test_local_completeness_predictions():
    rows = []
    for key, label in [("incidence", "Incidence"), ("field", "Field"),
                       ("error", "Field less prediction"), ("veto", "Interaction")]:
        row = [label]
        for pop in ("A-R", "E-R"):
            r = select("radio_completeness_test", metric=key, contrast=pop, **PRIMARY_GRID)
            row.append(limit_cm(r, 3, 100) if key == "incidence" else limit_cm(r))
        rows.append(row)
    check_table(CM, "forecast", rows)


def test_local_completeness_pairs():
    rows = []
    for category, terms in [
        ("Pair contribution", [("max2", "$b=2$"), ("max3", "$b=3$"), ("max4plus", r"$b\ge4$")]),
        ("Exclusion", [("survive" + n, r"$C\le" + n + "$") for n in "234"]),
        ("Common support", [("three_d21", "$2-1$"), ("three_d32", "$3-2$"),
                            ("three_curve", "$(3-2)-(2-1)$")])]:
        for key, label in terms:
            r = select("radio_tail_test", metric=key, **PRIMARY_GRID)
            rows.append([category, label, limit_cm(r), fmt(r, "se", 2, 1000)])
    check_table(CM, "pairs", rows)


def test_local_completeness_steps():
    rows = []
    query = dict(tag="act", cut="all", left="y4_21", right="mv_low", **PRIMARY_GRID)
    for key, label in [("d21", "$2-1$"), ("d32", "$3-2$"), ("curve", "Second less first")]:
        row = [label]
        for field, places in [("y4_21", 2), ("mv_low", 3)]:
            row.append(limit_cm(select("tail_shape_tests", field=field, metric=key, **query), places))
        rows.append(row)
    check_table(CM, "steps", rows)


def test_local_completeness_joint():
    rows = []
    for field, label in [
            ("y4_21", r"Standard $y$, $2.1\arcmin$"), ("y4_broad", "Standard $y$, broad"),
            ("cib4_broad", "One CIB constraint, broad"), ("triple_broad", "Three constraints, broad"),
            ("k_mv", "Minimum variance"), ("k_tt", "Temperature only"),
            ("k_pol", "Polarization only"), ("k_curl", "Curl"), ("k_diff", "Frequency difference")]:
        query = dict(sample="cap", area="joint", field=field, **PRIMARY_GRID)
        r = select("tail_composition_total", metric="direct", **query)
        share = select("tail_composition_share", **query)
        assert share["kind"] in {"bounded", "all"}
        ratio = "All real" if share["kind"] == "all" else limit_cm(share, 1, 100, "fraction")
        rows.append([label, limit_cm(r, 3 if field.startswith("k_") else 2), ratio])
    check_table(CM, "common", rows)


def test_original_completeness_response_and_low_power():
    source = (papers.ROOT / "reports" / (CM + ".tex")).read_text()
    initial = select("radio_completeness_ratios", weights="comp", radius=126,
                     contrast="A-R", step="initial")
    effect = select("radio_completeness_test", metric="field", contrast="A-R", **PRIMARY_GRID)
    high = select("radio_tail_ratios", numerator="high", **PRIMARY_GRID)
    assert fmt(effect, "value", 2, 1000) + r"\pm" + fmt(effect, "se", 2, 1000) in source
    for key in ["estimate", "lo", "hi"]:
        assert fmt(initial, key, 1, 100) in source
    assert fmt(high, "value", 1, 100) + r"\%" in source
    injection = select("tail_matched_injection", tag="old", method="projected")
    assert fmt(injection, "rejection", 1, 100) + r"\%" in source
    rank = select("tail_matched_test", sample="cap", area="joint",
                  left="y4_broad", right="k_mv", **PRIMARY_GRID)
    assert fmt(rank, "upper", 3) in source and fmt(rank, "boot", 3) in source


def test_parent_samples_and_challenges_in_paper():
    rows = []
    for sample, name in (("full", "Full"), ("core", "Central"), ("ends", "Ends")):
        row = [name]
        for pop in ("LRG", "random"):
            r = select("lrg_parent_support", pop=pop, sample=sample)
            row.append(f"{int(r['n']):,}")
        for mode in ("local_c", "catalogue"):
            r = select("lrg_parent_test", mode=mode, sample=sample, **PRIMARY_GRID)
            row.append(limit_cm(r))
        rows.append(row)
    check_table(CM, "extended", rows)
    rows = []
    for name, stem, query in (("ACT", "lrg_alignment_test", {}),
                              ("eRASS1", "lrg_xray_test", {"sample":"outside"})):
        for dz in ("compatible", "separated"):
            row = [name, dz.capitalize()]
            for field, digits, scale in (("probability",1,1.e6), ("y4",3,1000)):
                r = select(stem, dz=dz, field=field, **query, **PRIMARY_GRID)
                row.append(limit_cm(r, digits, scale))
            rows.append(row)
    check_table(CM, "align", rows)


def test_extended_abstract_claims():
    source = (papers.ROOT / "reports" / (CM + ".tex")).read_text()
    abstract = source.split(r"\end{summary}")[0]
    r = select("lrg_parent_test", sample="full", mode="catalogue", **PRIMARY_GRID)
    assert fmt(r,"value",2,1000) + r"\pm" + fmt(r,"se",2,1000) in abstract
    for key, mode in (("fractional","local_c"), ("fractional","catalogue"), ("high_share","local_c")):
        r = select("lrg_parent_ratios", sample="full", target=key, mode=mode, **PRIMARY_GRID)
        assert fmt(r,"value",1,100) + r"\%" in abstract
        if mode == "catalogue":
            assert fmt(r,"lo",1,100) + "$--$" + fmt(r,"hi",1,100) in abstract
    r = select("lrg_parent_levels", sample="full", area="joint", stat="unit", pop="difference", field="y4")
    assert fmt(r,"value",2,1000) in abstract
    r = select("lrg_alignment_test", dz="separated", field="y4", **PRIMARY_GRID)
    assert fmt(r,"value",2,1000) + r"\pm" + fmt(r,"se",2,1000) in abstract
    table = [select("lrg_xray_test", sample="outside", field=k, dz=d, **PRIMARY_GRID)
             for k in ["probability", "y4"] for d in ["compatible","separated"]]
    assert sum(float(r["lo"]) > 0 for r in table) == 1
    assert "three of four predictions fail" in source
