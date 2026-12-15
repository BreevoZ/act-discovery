"""Content, package integrity and consistency with the reported measurements."""
from io import BytesIO
from zipfile import ZipFile
import re
import xml.etree.ElementTree as ET

from PIL import Image
import pytest

from actx import talk, talk_pptx as office


def test_format_and_quantities():
    row = {"value": "-0.0025848", "se": "0.001434"}
    assert talk.value_error(row) == "−2.58 ± 1.43"
    assert talk.num(row, sign=True) == "−2.58"
    assert talk.num(talk.parent_fraction("catalogue"), 100, 1) == "61.3"
    assert talk.num(talk.parent_fraction("local_c"), 100, 1) == "50.3"
    assert talk.value_error(talk.radio_value("residual")) == "−2.58 ± 1.43"
    assert talk.num(talk.ratio("separated", "pooled", "score"), 100, 1) == "101.5"


def test_graphics_are_in_bounds():
    assert talk.box(0, 0, 960, 540) == [0., 0., 1., 1.]
    s = talk.Slide(1, "Example", "Numerical axes")
    ax = s.forest(200, 200, 400, 100, ["Field"], (-2, 2), [-1, 0, 1], "Quantity")
    with pytest.raises(ArithmeticError, match="clipped"):
        talk.point(ax, 0, (1., 0., 2.5))
    with pytest.raises(ValueError, match="editable"):
        s.text(1, 2, "a\nb")
    s.figure.clear()


def test_minimal_package_round_trip():
    image = BytesIO()
    Image.new("RGB", (16, 9), "white").save(image, "PNG")
    caption = office.Label("x > 1 & y < 3", 100, 50, 220, 24, "#000066", True, "center")
    with pytest.raises(ValueError, match="outside"):
        office.text_label(3, caption)
    title = office.Label(caption.value, 200, 50, 220, 24, "#000066", True, "center")
    page = office.Page("Test < & >", (title,), image.getvalue(), "Check", ("中文 & 数值",))
    blob = office.presentation("Deck", [page])
    assert blob == office.presentation("Deck", [page])
    with pytest.raises(ValueError, match="missing slide"):
        office.presentation("Deck", [])
    with ZipFile(BytesIO(blob)) as archive:
        doc = ET.fromstring(archive.read("ppt/slides/slide1.xml"))
        assert doc.find(".//{"+office.A+"}t").text == caption.value


def test_common_sky_and_controlled_hiding():
    info = talk.pair_data()
    n = (float(info["rho_critical"]) + 1.) / 2.
    vis, double = talk.pair_response(.5, info)
    assert vis == pytest.approx(-float(info["shortfall"])*1000)
    assert double == 0.
    low, high = talk.pair_response(n, info)
    assert abs(low) == pytest.approx(abs(high))
    row = talk.one("lrg_boss_test", sample="difference", **talk.PRIMARY)
    assert talk.num(row) == "5.67"
    assert n == pytest.approx(.537177, abs=1.e-6)


def test_public_talk():
    notes = talk.notes()
    assert set(notes) == set(range(1, len(talk.SLIDES)+1))
    assert "61.3%" in "".join(notes[3])
    assert "1.397" in "".join(notes[5])
    assert "31.03" in "".join(notes[10])
    assert "5.67" in "".join(notes[17])
    assert "53.7%" in "".join(notes[18])
    assert "1.229" in "".join(notes[19])
    raw = (talk.ROOT_REPORT / "presentation_zh.md").read_text()
    assert not re.search(r"^% .*_TALK$", raw, re.M)
    assert (talk.ROOT_REPORT / "act_talk.pdf").read_bytes().rstrip().endswith(b"%%EOF")
    with ZipFile(talk.ROOT_REPORT / "act_talk.pptx") as archive:
        names = set(archive.namelist())
        assert archive.testzip() is None
        slides = [name for name in names if re.fullmatch(r"ppt/slides/slide\d+\.xml", name)]
        assert len(slides) == len(notes)
        for i, paragraphs in notes.items():
            assert len(paragraphs) >= 2
            path = f"ppt/notesSlides/notesSlide{i}.xml"
            assert tuple(t.text for t in ET.fromstring(archive.read(path)).iter("{"+office.A+"}t")) == paragraphs
            with Image.open(BytesIO(archive.read(f"ppt/media/plot{i}.png"))) as graphic:
                assert graphic.size == (2560, 1440)
                graphic.verify()
            xml = ET.fromstring(archive.read(f"ppt/slides/slide{i}.xml"))
            assert xml.find(".//{"+office.P+"}cSld").attrib["name"].strip()
            assert {x.attrib["typeface"] for x in xml.iter("{"+office.A+"}latin")} == {"Calibri"}
            assert len(list(xml.iter("{"+office.A+"}t"))) >= 7
