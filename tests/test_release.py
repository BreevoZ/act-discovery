"""Checks for reader-facing files, distinct from the offline survey workflow."""
from pathlib import Path
import re
from urllib.parse import unquote

ROOT = Path(__file__).resolve().parents[1]
REPORTS = ROOT / "reports"


def test_reader_links_and_study_coverage():
    pages = [ROOT/"README.md"] + [REPORTS/name for name in
             ("working_papers.md", "study_index.md", "measurement_check.md",
              "data_credits.md", "presentation_zh.md")]
    coverage = set()
    for path in pages:
        for link in re.findall(r"\]\(([^ )\n]+)", path.read_text()):
            if link.startswith(("http://", "https://")):
                continue
            file, _, fragment = link.partition("#")
            dest = (path.parent/unquote(file)).resolve() if file else path
            assert dest.is_relative_to(ROOT) and dest.exists(), (path, link)
            if path.name == "study_index.md":
                coverage.add(dest)
            if fragment and dest.suffix == ".md":
                headings = re.findall(r"^#+ (.*)$", dest.read_text(), re.M)
                slugs = {re.sub(r"[^\w -]", "", h.lower()).replace(" ", "-") for h in headings}
                assert unquote(fragment) in slugs, (path, link)
    assert set(REPORTS.glob("*.md")) - {REPORTS/"study_index.md"} <= coverage


def test_distribution_inventory():
    # Rebuilds on other machines can differ in fonts and compression. Check
    # actual bytes separately via sha256sum -c on the distributed checkout.
    inventory = (REPORTS/"presentation.sha256").read_text().splitlines()
    for entry in inventory:
        assert re.fullmatch(r"[a-f0-9]{64}  (figures|reports)/[\w.]+", entry)
    paths = {ROOT / line[66:] for line in inventory}
    expected = set((ROOT/"figures").glob("paper_*.pdf"))
    expected.add(ROOT/"figures/paper_weight.png")
    expected.update(REPORTS/name for name in ("act_talk.pdf", "act_talk.pptx", "act_handout.pdf"))
    expected.update(REPORTS.glob("*_paper.pdf"))
    assert len(paths) == len(inventory) and paths == expected
    assert all(p.is_file() and p.stat().st_size > 1024 for p in paths)


def test_handout_links_and_measurements():
    source = (REPORTS/"act_handout.tex").read_text()
    paper = (REPORTS/"radio_veto_paper.tex").read_text()
    assert r"\qrcode" in source and "https://github.com/BreevoZ/act-discovery}" in source
    for path in re.findall(r"\\repo\{([^}]+)\}", source):
        assert (ROOT / path).is_file()
    for name in ("Disk", "Annulus"):
        line, = [s for s in source.splitlines() if s.startswith(name+" &")]
        assert line.replace("$+", "$") in paper
    for value in [r"1,046,609", "20.50", "33.07", r"61.3\%", r"50.3\%",
                  r"12.57\pm0.88", "0.00109", "31.03", "0.613"]:
        assert value in source
