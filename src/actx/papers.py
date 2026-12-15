"""Offline production of local manuscripts. Use reviewed sources from the checkout."""
import argparse
import hashlib
import os
from pathlib import Path
import re
import subprocess
import tempfile

from .compact import ROOT, staging

TITLES = ("act_filter_paper", "radio_veto_paper", "completeness_paper")
DOCUMENTS = (*TITLES, "act_handout")
EPOCH = "1797206400"


def validate_log(log):
    # Inspect the last pass only, since earlier passes may have open references.
    bad = [line for line in log.splitlines() if re.search(
        r"^!|Overfull \\[hv]box|^Missing character|undefined references|"
        r"multiply defined|LaTeX Warning:|Package .+ Warning:|pdfTeX warning", line)]
    if bad:
        raise ValueError("\n".join(bad[:20]))


def validate_output(source, content, metadata, fonts, urls):
    """Catch wrong page breaks, missing glyph mappings and lost external links."""
    pages = [len(p.strip()) for p in content.split("\f") if p.strip()]
    count = 1 + len(re.findall(r"^\\newpage\b", source, re.M))
    if len(pages) != count or min(pages) < 400 or not re.search(
            rf"^Pages:\s+{count}\s*$", metadata, re.M):
        raise ValueError("Unexpected page break or near-empty page")
    if "??" in content or not re.search(r"^Title:\s+\S", metadata, re.M):
        raise ValueError("Check text, links and metadata")
    if str(ROOT) in content or str(ROOT) in metadata:
        raise ValueError("A project path reached the paper")
    # Poppler reports emb, sub, uni and the two-part object ID at the right.
    entries = [x for x in fonts.splitlines()[2:] if x.strip()]
    if not entries or any(len(x.split()) < 8 or x.split()[-5] != "yes" or
                          x.split()[-3] != "yes" or "Type 3" in x for x in entries):
        raise ValueError("Use embedded outline fonts with Unicode mappings")
    project = "https://github.com/BreevoZ/act-discovery"
    expected = {project, *re.findall(r"\\href\{([^{}]+)\}", source)}
    expected.update(project + "/blob/main/" + name
                    for name in re.findall(r"\\repo\{([^{}]+)\}", source))
    rendered = {x.split()[-1] for x in urls.splitlines()[1:] if x.strip()}
    if rendered != expected or not all(x.startswith("https://") for x in rendered):
        raise ValueError("Check PDF hyperlinks against the manuscript")
    return pages


def build(name):
    if name not in DOCUMENTS:
        raise ValueError("Unknown paper")
    src = ROOT / "reports" / (name + ".tex")
    if src.is_symlink() or not src.is_file():
        raise ValueError("Expected a regular manuscript")
    tmp = ROOT / ".local" / "tmp"
    if tmp.resolve() != tmp:
        raise ValueError("Use the project scratch directory")
    tmp.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=tmp, prefix="tex-") as folder:
        work = Path(folder)
        env = os.environ.copy()
        env.update(SOURCE_DATE_EPOCH=EPOCH, FORCE_SOURCE_DATE="1", TZ="UTC",
                   TEXMFHOME=str(work / "home"), TEXMFVAR=str(work / "var"),
                   TEXMFCONFIG=str(work / "config"), TEXMFOUTPUT=folder,
                   openout_any="p", MKTEXPK="0", MKTEXTFM="0", MKTEXMF="0")
        tex = ["pdflatex", "-no-shell-escape", "-interaction=nonstopmode",
               "-halt-on-error", "-file-line-error", "-output-directory=" + folder,
               str(src.relative_to(ROOT))]
        for _ in range(3):
            run = subprocess.run(tex, cwd=ROOT, env=env, timeout=60, text=True,
                                 errors="replace", stdout=subprocess.PIPE,
                                 stderr=subprocess.STDOUT, check=False)
            if run.returncode:
                raise RuntimeError(run.stdout[-2500:])
        log = (work / (name + ".log")).read_text(errors="replace")
        validate_log(log)
        pdf = work / (name + ".pdf")
        data = pdf.read_bytes()
        if not data.startswith(b"%PDF-") or not data.rstrip().endswith(b"%%EOF"):
            raise ValueError("Incomplete PDF")
        meta = subprocess.check_output(["pdfinfo", str(pdf)], env=env, timeout=20, text=True)
        content = subprocess.check_output(["pdftotext", "-layout", str(pdf), "-"],
                                          env=env, timeout=20, text=True)
        fonts = subprocess.check_output(["pdffonts", str(pdf)], env=env, timeout=20, text=True)
        urls = subprocess.check_output(["pdfinfo", "-url", str(pdf)], env=env, timeout=20, text=True)
        pages = validate_output(src.read_text(), content, meta, fonts, urls)
        with staging(src.with_suffix(".pdf")) as f:
            os.fchmod(f.fileno(), 0o644)
            f.write(data)
        print(name, "page lengths", pages, "bytes", len(data), hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=DOCUMENTS)
    build(parser.parse_args().name)
