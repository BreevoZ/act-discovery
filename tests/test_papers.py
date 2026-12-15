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

def test_amplitude_calibration_table():
    rows = []
    for order in ("compatible", "separated"):
        for idx, region in enumerate(("first", "second"), 1):
            query = dict(region=region, order=order, **PRIMARY_GRID)
            data = [select("lrg_amplitude_levels", model=model, pop="difference", **query)
                    for model in ("observed", "score", "amplitude")]
            final = select("lrg_amplitude_test", family="calibration", term="error", **query)
            assert float(final["value"]) == pytest.approx(
                float(data[0]["value"])-float(data[2]["value"]), abs=2.e-14)
            rows.append([order.title(), str(idx), *["$"+fmt(row, "value", 3, 1000)+"$" for row in data],
                         limit_cm(final, 3)])
    check_table(CM, "calibration", rows)


def test_radio_abstract_and_extensions():
    src = (papers.ROOT / "reports/radio_veto_paper.tex").read_text()
    abstract = src.split(r"\end{summary}")[0]
    for sample in ("galaxy", "random", "residual"):
        for field in ("ap", "disk", "annulus"):
            if sample == "residual" and field != "ap":
                continue
            r = select("radio_random_profile", test="main", sample=sample, stage="D_change",
                       map="y4", field=field, radius=2.1)
            label = fmt(r, "value", 2, 1000)+r"\pm"+fmt(r, "se", 2, 1000)
            assert label in (abstract if field == "ap" else src)
    r = select("radio_scales_contrast", case="main", sample="residual", cut="D",
               layer="y4", field="ap", term="aperture")
    assert fmt(r, "value", 2, -1000)+r"\pm"+fmt(r, "se", 2, 1000) in abstract
    for population in ("paired_A-E", "overlap_A-E"):
        r = select("radio_populations_test", label=population, family="union", **PRIMARY_GRID)
        for key in ("error", "lo", "hi"):
            assert fmt(r, key, 2, 1000) in src
    for tracer in ("E", "E-R"):
        r = select("radio_incidence_offsets_test", contrast=tracer, radius=126, **PRIMARY_GRID)
        for key in ("value", "lo", "hi"):
            assert fmt(r, key, 3, 100) in src


def test_filter_abstract_and_precision_checks():
    src = (papers.ROOT / "reports/act_filter_paper.tex").read_text()
    abstract = src.split(r"\end{summary}")[0]
    upper = []
    for area in AREAS:
        row = select("act_filter_translate_main", case="main", area=area,
                     method="matched", term="fraction")
        assert fmt(row, "value", 1, 100)+r"\%" in abstract
        row = select("act_filter_precision_holdout", area=area)
        assert fmt(row, "lower", 2, 1.e12)+r"\times10^{-12}" in src
        for layer in ("y4", "tsznull"):
            row = select("act_filter_robust_main", area=area, layer=layer, method="robust")
            upper.append(fmt(row, "upper", 3))
    assert min(upper) in abstract and max(upper) in abstract
    options = [dict(area=area, direction=d, layer="triple", main=1)
               for area in AREAS for d in ("north", "east")]
    raw = [select("act_filter_precision_band", **opt) for opt in options]
    check = [select("act_filter_precision_carrier", carrier=5400, **opt) for opt in options]
    pos, count = (sum(int(t[k]) for t in raw) for k in ("positive", "strips"))
    assert f"{pos} of {count:,}" in src
    assert sum(int(t["positive"]) for t in check) == 0


@pytest.mark.parametrize("title", papers.TITLES)
def test_literature_graphics_and_data_links(title):
    import re

    src = (papers.ROOT / "reports" / (title+".tex")).read_text()
    cites = {tag for v in re.findall(r"\\cite\{([^{}]*)\}", src) for tag in v.split(",")}
    refs = re.findall(r"\\bibitem\{(\w+)\}", src)
    assert len(refs) == len(set(refs)) and set(refs) == cites
    assert not re.search(r"^% .+_RESULTS", src, re.M)
    assert "OpenAI Codex" in src and "peer review" in src
    charts = re.findall(r"\\fig\{([^{}]+)\}", src)
    assert charts and len(charts) == len(set(charts))
    for name in charts:
        data = (papers.ROOT / "figures" / (name+".pdf")).read_bytes()
        assert data.startswith(b"%PDF") and data.rstrip().endswith(b"%%EOF")
    for path in re.findall(r"\\repo\{([^{}]+)\}", src):
        assert (papers.ROOT / path).is_file(), path

def test_boss_transfer_table_and_abstract():
    rows = []
    labels = ["All centres", r"No DESI LRG within $2\arcsec$",
              "Displaced mean, unmatched", "Centre minus displaced mean"]
    for label, k in zip(labels, ("all", "unmatched", "offset", "difference"), strict=True):
        r = select("lrg_boss_test", **PRIMARY_GRID, sample=k)
        info = select("lrg_boss_support", area="all", sample=k)
        num = lambda v: fmt(r, v, 2, 1000)
        rows.append([label, f"{int(info['n']):,}", "$"+num("value")+"$",
                     "$["+num("lo")+", "+num("hi")+"]$"])
        assert (float(r["lo"]) > 0.) == (k != "offset")
    check_table(CM, "boss", rows)


def test_boss_and_sensitivity_claims():
    tex = (papers.ROOT / "reports" / (CM+".tex")).read_text()
    y = dict(field="y4", model="any")
    all_centres = select("lrg_redshift_stress", population="all", **y)
    phot = select("lrg_redshift_stress", population="photometric", **y)
    mixed = select("lrg_redshift_mixed", population="spec_after_phot", field="y4")
    assert float(all_centres["before"]) > 0. > float(all_centres["at"])
    assert int(phot["crossing"]) == -1 and float(phot["lower"]) > 0.
    for value in (all_centres["crossing"], mixed["crossing"],
                  fmt(all_centres, "k10", 3, 1000), fmt(phot, "lower", 3, 1000)):
        assert "$"+value+"$" in tex or " "+value+" " in tex
    pairs = select("lrg_boss_pairs_effects", field="y4", area="all")
    assert f"{int(pairs['pairs']):,}" in tex.replace("{,}", ",")
    for v, scale in [("rmse_equal", 1000), ("rmse_double", 1000), ("odds_critical", 1)]:
        assert fmt(pairs, v, 3, scale) in tex
    for k in ("shortfall", "rmse_gain"):
        r = select("lrg_boss_pairs_test", stat=k, **PRIMARY_GRID)
        assert "["+fmt(r, "lo", 2, 1000)+","+fmt(r, "hi", 2, 1000)+"]" in tex


def test_manuscript_page_font_and_link_checks():
    root = "https://github.com/BreevoZ/act-discovery"
    source = "\\repo{results/a.csv}{A}\n\\newpage\n\\href{https://example.org/x}{B}"
    body = "title " * 100 + "\f" + "text " * 100
    meta = "Title: A\nPages: 2"
    fonts = "name type encoding emb sub uni object ID\n---\nRoman Type 1 Custom yes yes yes 2 0"
    urls = ("Page Type URL\n1 Annotation " + root + "\n1 Annotation " + root +
            "/blob/main/results/a.csv\n2 Annotation https://example.org/x")
    args = [source, body, meta, fonts, urls]
    assert papers.validate_output(*args) == [599, 499]
    for idx, bad in ((1, body.replace("\f", "")), (1, body + "??"), (2, "Pages: 2"),
                     (2, meta + "\n" + str(papers.ROOT)), (2, meta.replace("2", "3")),
                     (3, fonts.replace("Type 1", "Type 3")), (3, fonts.replace("yes", "no", 1)),
                     (3, fonts.replace("yes 2", "no 2")), (4, urls.replace("results/", "report/")),
                     (4, urls + "\n2 Annotation file:///bad")):
        with pytest.raises(ValueError):
            papers.validate_output(*args[:idx], bad, *args[idx+1:])


def test_directional_contrasts():
    rows = []
    labels = (r"Full sample, $\F$", r"Common sites, $\F$", "Common sites, $U$",
              r"Common sites, $U-\F$")
    keys = ("native", "matched", "broad", "broad_matched")
    for label, mode in zip(labels, keys, strict=True):
        row = [label]
        for order in ("compatible", "separated"):
            r = select("lrg_spectral_test", window=mode, field="triple_delta",
                       order=order, **PRIMARY_GRID)
            row.append(limit_cm(r, 3).replace(", ", ","))
        rows.append(row)
    check_table(CM, "direction", rows)


def prose_errors(stem):
    """All decimal estimates with an explicit SE, outside the separately tested tables."""
    import re

    src = (papers.ROOT / "reports" / (stem + ".tex")).read_text()
    out = {}
    for index, page in enumerate(src.split(r"\newpage"), 1):
        body = re.sub(r"\\begin\{center\}.*?\\end\{center\}", "", page, flags=re.S)
        found = re.findall(r"(-?\d+\.\d+)\\pm(\d+\.\d+)", body)
        if found:
            out[index] = found
    return out


def estimate(stem, digits=2, cols=("value", "se"), reverse=False, **query):
    # These products store y in micro-y, temperatures in microkelvin or convergence
    # in absolute units. The corresponding manuscript units are all 1000x smaller.
    data = select(stem, **query)
    return fmt(data, cols[0], digits, -1000 if reverse else 1000), fmt(data, cols[1], digits, 1000)


def test_radio_prose_errors():
    def matched(sample, stage, field="ap", test="main", digits=2, reverse=False):
        return estimate("radio_random_profile", digits, test=test, sample=sample, stage=stage,
                        field=field, map="y4", radius=2.1, reverse=reverse)

    def uniform(area, case="main", stage="exchange"):
        return estimate("radio_uniform_profile", area=area, case=case, stage=stage,
                        field="ap", map="y4")

    def scales(term="aperture", layer="y4", reverse=False):
        return estimate("radio_scales_contrast", sample="residual", case="main",
                        cut="D", layer=layer, field="ap", term=term, reverse=reverse)

    def symmetric(case):
        return estimate("radio_symmetric_main", area="act", weight="full",
                        term="center", case=case)

    def central(area, step, layer="y4"):
        return estimate("radio_central_parts", area=area, sample="residual",
                        component=step, layer=layer, term="aperture")

    def marked(region, term):
        return estimate("radio_marks_main", cols=("error", "se"), model="joint",
                        validation=region, term=term, sample="residual", layer="y4")

    def tracer_change():
        # The redshift-matched and parent estimates share draws and training profiles.
        low, high = "paired_A-E", "overlap_A-E"
        a, b = [float(select("radio_populations_test", label=tag, family="union",
                             **PRIMARY_GRID)["error"]) for tag in (low, high)]
        def cov(i, j):
            return float(select("radio_populations_cov", left=i, right=j)["covariance"])
        sigma = (cov(low, low) + cov(high, high) - 2 * cov(low, high)) ** .5
        return f"{1000*(b-a):.2f}", f"{1000*sigma:.2f}"

    expected = {}
    expected[1] = [matched(tag, "D_change") for tag in ("galaxy", "random", "residual")]
    expected[1] += [scales(reverse=True), marked("joint", "X126")]
    expected[3] = [matched("random", "all", digits=3), matched("random", "D_change"),
                   matched("random", "A_change", reverse=True), matched("galaxy", "all")]
    expected[3] += [matched(s, "D_change", k) for s in ("galaxy", "random")
                    for k in ("disk", "annulus")]
    expected[4] = [matched("random", "exchange", test=k) for k in ("main", "west", "east")]
    expected[4] += [uniform("south", stage=k) for k in ("D_change", "A_change", "joint_change")]
    expected[4] += [uniform(a, c) for a in ("south", "north") for c in ("main", "shifted")]
    expected[4] += [uniform("strip", k) for k in ("paired_full", "paired_flux20")]
    expected[5] = [scales(t) for t in ("ap_small_veto", "ap_large_veto", "aperture")]
    expected[6] = [estimate("radio_scales_retained_main", case="separate", aperture=2.1,
                            veto=2.1, sample=k) for k in ("expected_raw", "adjusted")]
    keys = [("common", "raw"), ("common", "adjusted"), ("five", "raw"),
            ("prior_overlap", "raw"), ("all", "raw")]
    expected[6] += [estimate("radio_scales_retained_contrast", case=c, sample=s, width=6,
                             shift=0, term="aperture") for c, s in keys]
    expected[7] = [estimate("radio_count_galaxy", 1, sample="inside", kind="pooled",
                            radius=2.1, region="D", term="delta", map="y4"),
                   symmetric("original"), symmetric("galaxy_only"),
                   estimate("radio_symmetric_parts", area="act", sample="random", cut="D",
                            layer="y4", term="center", component="removed", reverse=True),
                   symmetric("symmetric")]
    expected[8] = [symmetric(k) for k in ("removed", "within", "composition")]
    expected[8] += [estimate("radio_central_trace", 1, ("conditional", "cond_se"), area="act",
                             sample=k, radius=10, obs="aperture", layer="y4")
                    for k in ("galaxy", "random")]
    expected[8] += [central(a, s) for a in ("act", "west_both") for s in ("C", "H")]
    expected[10] = [marked(k, "X126") for k in ("middle_ra", "outer_ra")]
    expected[10] += [marked("joint", k) for k in ("C", "H")]
    expected[10] += [estimate("radio_transport_main", cols=("error", "error_se"),
                              model="fine", validation="joint", sample="random",
                              term="X126", layer="y4")]
    expected[11] = [tracer_change()]
    expected[12] = [scales(layer=k) for k in ("cib4", "triple")]
    expected[12] += [central("act", k, "triple") for k in ("C", "H")]
    expected[13] = [uniform("south", "split", "D_change"), uniform("north", "split", "joint_change")]
    expected[15] = [estimate("radio_count_series", area="north", radius=2.1, region="D",
                             rate=1, term=t, map="y4") for t in ("normalization", "excess")]
    expected[15] += [estimate("radio_count_partition", 1, sample="snr12", case="O", part="all")]
    expected[15] += [estimate("radio_rotation_main", 1, sample="ACT", variant="main",
                              radius=2.1, case=k, stage="exchange", map="y4") for k in ("O", "B", "O-B")]
    assert expected == prose_errors("radio_veto_paper")


def test_weight_prose_errors():
    def level(stat="change_local_c", area="joint", pop="difference", sample="full", field="y4"):
        return estimate("lrg_parent_levels", area=area, pop=pop, sample=sample,
                        field=field, stat=stat)

    def matched(metric, contrast="A-R"):
        return estimate("radio_completeness_levels", weights="comp", area="joint",
                        radius=126, contrast=contrast, metric=metric)

    def tail(metric, limit=0):
        return estimate("radio_tail_effects", area="joint", radius=2.1, metric=metric,
                        field="y4", limit=limit)

    def align(dz="separated", case="all", xray=False):
        if xray:
            return estimate("lrg_xray_effects", 3, sample="outside", area="joint", pop="difference",
                            radius="inner", dz=dz, case=case, stat="change", field="y4")
        return estimate("lrg_alignment_effects", 3, area="joint", pop="difference",
                        radius="inner", dz=dz, case=case, stat="change", field="y4")

    expected = {}
    expected[1] = [estimate("lrg_parent_test", sample="full", mode="catalogue", **PRIMARY_GRID),
                   estimate("lrg_alignment_test", field="y4", dz="separated", **PRIMARY_GRID)]
    expected[3] = [level(k) for k in ("unit", "local_c", "catalogue")]
    expected[3] += [level(sample=k) for k in ("low", "high")]
    expected[4] = [level(pop="LRG"), level(pop="random"), level("change_raw_c"),
                   level("change_other"), level("large", pop="LRG")]
    expected[4] += [level(s, a) for s in ("change_local_c", "change_catalogue") for a in ("NGC", "SGC")]
    expected[5] = [estimate("lrg_boss_effects", area="all", sample=k, stat=v, field="y4")
                   for k, v in (("all", "equal"), ("far", "cp"))]
    expected[6] = [matched(k) for k in ("initial", "weighted", "change")]
    expected[6] += [matched("change", "A"), tail("survive2"), tail("clip2")]
    expected[7] = [estimate("radio_completeness_field", cols=("predicted", "predicted_se"),
                            depth="all", area="joint", contrast=k, weights="comp", step="before",
                            field="F21", layer="y4") for k in ("A-R", "E-R")]
    expected[7] += [matched(k) for k in ("composition", "within_hit", "within_clear")]
    expected[7] += [level(sample="radio_clear")]
    expected[8] = [level(sample="clusters_kept"), align(case="no_public_spec"), align(case="one")]
    expected[10] = [align(case="spec", xray=True), align("foreground"), align("background")]
    expected[11] = [estimate("lrg_orbit_effects", 3, case="complete", nb=6, field="y4",
                             order="sum", term=t) for t in ("radius", "angle")]
    expected[13] = [estimate("lrg_amplitude_effects", 3, order=k, term="error_"+t,
                             region="second_first", **PRIMARY_GRID)
                    for k in ("separated", "compatible") for t in ("score", "continuous", "uncertainty")]
    expected[14] = [estimate("tail_lensing_effects", 3, tag="lrg", cut="all", metric=k,
                             field="MV_low", **PRIMARY_GRID) for k in ("direct", "d21", "d32", "curve")]
    expected[14] += [estimate("tail_shape_effects", d, tag="act", cut="all", area="joint",
                              field=k, metric="direct") for k, d in (("y4_21", 2), ("mv_low", 3))]
    expected[15] = [estimate("tail_matched_increments", sample="cap", area="joint",
                             field=k, metric=step, **PRIMARY_GRID)
                    for k in ("y4_broad", "k_mv") for step in ("d21", "d32")]
    expected[16] = [level(field=k) for k in ("cib4", "triple", "tsznull")]
    expected[18] = [tail("three_curve", 5)]
    expected[19] = [estimate("radio_completeness_test", contrast="A-R", metric="field", **PRIMARY_GRID)]
    assert expected == prose_errors(CM)
