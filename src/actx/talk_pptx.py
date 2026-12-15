"""Build an offline PowerPoint companion to the vector talk.

The numerical graphics remain fixed for presentation. Headings and text are
editable, and speaker notes have their own notes parts. There are no linked
media, private template properties or embedded spreadsheets. See the
PresentationML references in reports/working_papers.md.
"""
from dataclasses import dataclass
from io import BytesIO
from pathlib import PurePosixPath
import posixpath
import xml.etree.ElementTree as ET
from xml.sax.saxutils import escape, quoteattr
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

WIDTH, HEIGHT = 960, 540
A = "http://schemas.openxmlformats.org/drawingml/2006/main"
P = "http://schemas.openxmlformats.org/presentationml/2006/main"
R = "http://schemas.openxmlformats.org/officeDocument/2006/relationships"
BASE = "http://schemas.openxmlformats.org/package/2006"
NS = f'xmlns:p="{P}" xmlns:a="{A}" xmlns:r="{R}"'
START = '<?xml version="1.0" encoding="UTF-8" standalone="yes"?>'
STYLE = 'application/vnd.openxmlformats-officedocument.'
PALETTE = ("<p:clrMap bg1=\"lt1\" tx1=\"dk1\" bg2=\"lt2\" tx2=\"dk2\" "
        'accent1="accent1" accent2="accent2" accent3="accent3" accent4="accent4" '
        'accent5="accent5" accent6="accent6" hlink="hlink" folHlink="folHlink"/>')
MAPPING = '<p:clrMapOvr><a:masterClrMapping/></p:clrMapOvr>'


@dataclass(frozen=True)
class Label:
    value: str
    x: float
    y: float
    width: float
    size: float
    color: str
    bold: bool
    align: str
    role: str = "Text"


@dataclass(frozen=True)
class Page:
    title: str
    labels: tuple[Label, ...]
    background: bytes
    description: str
    notes: tuple[str, ...]


def emu(pt):
    return int(round(12700*pt))


def rels(items):
    tags = []
    for i, (kind, link) in enumerate(items, start=1):
        relation = kind if "://" in kind else R+"/"+kind
        tags.append(f'<Relationship Id="rId{i}" Type="{relation}" Target="{link}"/>')
    return f'<Relationships xmlns="{BASE}/relationships">{"".join(tags)}</Relationships>'


def xfrm(x, y, w, h):
    return (f'<a:xfrm><a:off x="{emu(x)}" y="{emu(y)}"/>'
            f'<a:ext cx="{emu(w)}" cy="{emu(h)}"/></a:xfrm>')


def tree(part=""):
    return ('<p:spTree><p:nvGrpSpPr><p:cNvPr id="1" name=""/><p:cNvGrpSpPr/>'
            '<p:nvPr/></p:nvGrpSpPr><p:grpSpPr><a:xfrm><a:off x="0" y="0"/>'
            '<a:ext cx="0" cy="0"/><a:chOff x="0" y="0"/><a:chExt cx="0" cy="0"/>'
            '</a:xfrm></p:grpSpPr>'+part+'</p:spTree>')


def text_label(idx, label):
    props = {"left": "l", "right": "r", "center": "ctr"}
    side = props[label.align]
    x = label.x - label.width*{"l": 0., "r": 1., "ctr": .5}[side]
    height = label.size*1.36
    y = label.y-height/2
    if x < -.01 or x+label.width > WIDTH+.01 or y < 0 or y+height > HEIGHT:
        raise ValueError(("text frame outside slide", label.value))
    size = int(round(label.size*100))
    name = quoteattr(f"{label.role} {idx}")
    rgb = label.color.removeprefix("#")
    shape = xfrm(x, y, label.width, height)
    return (f'<p:sp><p:nvSpPr><p:cNvPr id="{idx}" name={name}/>'
            '<p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr><p:spPr>'+shape+
            '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:noFill/>'
            '<a:ln><a:noFill/></a:ln></p:spPr><p:txBody><a:bodyPr wrap="none" '
            'anchor="ctr" lIns="0" tIns="0" rIns="0" bIns="0"><a:noAutofit/>'
            '</a:bodyPr><a:lstStyle/><a:p>'
            f'<a:pPr algn="{side}"><a:spcBef><a:spcPts val="0"/></a:spcBef>'
            '<a:spcAft><a:spcPts val="0"/></a:spcAft><a:buNone/></a:pPr>'
            f'<a:r><a:rPr lang="en-US" sz="{size}" b="{int(label.bold)}" dirty="0">'
            f'<a:solidFill><a:srgbClr val="{rgb}"/></a:solidFill>'
            '<a:latin typeface="Calibri"/><a:ea typeface="Microsoft YaHei"/></a:rPr>'
            f'<a:t>{escape(label.value)}</a:t></a:r>'
            f'<a:endParaRPr lang="en-US" sz="{size}"/></a:p></p:txBody></p:sp>')


def slide(page):
    alt = quoteattr(page.description)
    graphic = ('<p:pic><p:nvPicPr><p:cNvPr id="2" name="Plot and geometry" descr='+alt+
               '/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr>'
               '<p:nvPr/></p:nvPicPr><p:blipFill><a:blip r:embed="rId2"/>'
               '<a:stretch><a:fillRect/></a:stretch></p:blipFill><p:spPr>'+
               xfrm(0, 0, WIDTH, HEIGHT)+
               '<a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>')
    labels = (text_label(i, a) for i, a in enumerate(page.labels, 3))
    return (f'<p:sld {NS}><p:cSld name={quoteattr(page.title)}>'+
            tree(graphic+"".join(labels))+'</p:cSld>'+MAPPING+'</p:sld>')


def note_parts(paragraphs=()):
    thumb = ('<p:sp><p:nvSpPr><p:cNvPr id="2" name="Slide"/>'
             '<p:cNvSpPr><a:spLocks noGrp="1" noRot="1" noChangeAspect="1"/></p:cNvSpPr>'
             '<p:nvPr><p:ph type="sldImg"/></p:nvPr></p:nvSpPr><p:spPr>'+
             xfrm(36, 36, 468, 263.25)+'<a:prstGeom prst="rect"><a:avLst/>'
             '</a:prstGeom></p:spPr></p:sp>')
    words = "".join(
        '<a:p><a:pPr><a:spcAft><a:spcPts val="650"/></a:spcAft><a:buNone/></a:pPr>'
        '<a:r><a:rPr lang="zh-CN" sz="1400"><a:latin typeface="Calibri"/>'
        '<a:ea typeface="Microsoft YaHei"/></a:rPr>'
        f'<a:t>{escape(t)}</a:t></a:r><a:endParaRPr lang="zh-CN" sz="1400"/></a:p>'
        for t in paragraphs)
    notes = ('<p:sp><p:nvSpPr><p:cNvPr id="3" name="Speaker notes"/>'
             '<p:cNvSpPr/><p:nvPr><p:ph type="body" idx="1"/></p:nvPr></p:nvSpPr>'
             '<p:spPr>'+xfrm(36, 320, 468, 360)+'</p:spPr><p:txBody>'
             '<a:bodyPr/><a:lstStyle/>'+(words or "<a:p/>")+'</p:txBody></p:sp>')
    return '<p:cSld>'+tree(thumb+notes)+'</p:cSld>'


def theme():
    colors = dict(dk1="142D43", lt1="FFFFFF", dk2="213D55", lt2="F0F6F7",
                  accent1="007565", accent2="08689E", accent3="BA451A",
                  accent4="785192", accent5="566D7C", accent6="A0D3CA",
                  hlink="006A69", folHlink="785192")
    swatches = "".join(f'<a:{k}><a:srgbClr val="{v}"/></a:{k}>' for k, v in colors.items())
    fonts = ('<a:latin typeface="Calibri"/><a:ea typeface="Microsoft YaHei"/>'
             '<a:cs typeface="Calibri"/>')
    fill = '<a:solidFill><a:schemeClr val="phClr"/></a:solidFill>'
    lines = "".join(f'<a:ln w="{v}">{fill}<a:prstDash val="solid"/></a:ln>'
                    for v in (9525, 19050, 25400))
    effects = '<a:effectStyle><a:effectLst/></a:effectStyle>'*3
    return (f'<a:theme xmlns:a="{A}" name="Sky"><a:themeElements>'
            f'<a:clrScheme name="Sky">{swatches}</a:clrScheme>'
            f'<a:fontScheme name="Sky"><a:majorFont>{fonts}</a:majorFont>'
            f'<a:minorFont>{fonts}</a:minorFont></a:fontScheme>'
            f'<a:fmtScheme name="Sky"><a:fillStyleLst>{fill*3}</a:fillStyleLst>'
            f'<a:lnStyleLst>{lines}</a:lnStyleLst><a:effectStyleLst>{effects}</a:effectStyleLst>'
            f'<a:bgFillStyleLst>{fill*3}</a:bgFillStyleLst></a:fmtScheme>'
            '</a:themeElements></a:theme>')


def _relations(part):
    location = PurePosixPath(part)
    return str(location.parent / "_rels" / (location.name+".rels"))


def presentation(title, pages):
    """Return a reproducible .pptx archive after checking internal links."""
    if not pages or not all(p.notes and p.description and p.labels for p in pages):
        raise ValueError("missing slide or speaker notes")
    data, kinds = {}, {}

    def put(part, value, kind, links=()):
        if part in data:
            raise ValueError("duplicate part")
        data[part] = START+value
        if links:
            data[_relations(part)] = START+rels(links)
        kinds[part] = kind

    master = "slideMasters/slideMaster1.xml"
    template = "slideLayouts/slideLayout1.xml"
    notes = "notesMasters/notesMaster1.xml"
    style = "theme/theme1.xml"
    data["_rels/.rels"] = START+rels([
        ("officeDocument", "ppt/presentation.xml"),
        (BASE+"/relationships/metadata/core-properties", "docProps/core.xml")])
    put("docProps/core.xml",
        f'<cp:coreProperties xmlns:cp="{BASE}/metadata/core-properties" '
        'xmlns:dc="http://purl.org/dc/elements/1.1/">'
        f'<dc:title>{escape(title)}</dc:title><dc:language>en</dc:language>'
        '</cp:coreProperties>', "application/vnd.openxmlformats-package.core-properties+xml")
    put("ppt/"+style, theme(), STYLE+"theme+xml")
    put("ppt/"+master,
        f'<p:sldMaster {NS}><p:cSld>{tree()}</p:cSld>{PALETTE}'
        '<p:sldLayoutIdLst><p:sldLayoutId id="2147483649" r:id="rId1"/>'
        '</p:sldLayoutIdLst><p:txStyles><p:titleStyle/><p:bodyStyle/>'
        '<p:otherStyle/></p:txStyles></p:sldMaster>', STYLE+"presentationml.slideMaster+xml",
        [("slideLayout", "../"+template), ("theme", "../"+style)])
    put("ppt/"+template,
        f'<p:sldLayout {NS} type="blank" preserve="1"><p:cSld name="Blank">'
        f'{tree()}</p:cSld>{MAPPING}</p:sldLayout>', STYLE+"presentationml.slideLayout+xml",
        [("slideMaster", "../"+master)])
    put("ppt/"+notes,
        f'<p:notesMaster {NS}>{note_parts()}{PALETTE}<p:notesStyle/></p:notesMaster>',
        STYLE+"presentationml.notesMaster+xml", [("theme", "../"+style)])

    links = [("slideMaster", master), ("notesMaster", notes)]
    ids = []
    for i, page in enumerate(pages, 1):
        body = f"slides/slide{i}.xml"
        speaker = f"notesSlides/notesSlide{i}.xml"
        media = f"media/plot{i}.png"
        links.append(("slide", body))
        ids.append(f'<p:sldId id="{255+i}" r:id="rId{i+2}"/>')
        data["ppt/"+media] = page.background
        put("ppt/"+body, slide(page), STYLE+"presentationml.slide+xml",
            [("slideLayout", "../"+template), ("image", "../"+media),
             ("notesSlide", "../"+speaker)])
        put("ppt/"+speaker,
            f'<p:notes {NS}>{note_parts(page.notes)}{MAPPING}</p:notes>',
            STYLE+"presentationml.notesSlide+xml",
            [("notesMaster", "../"+notes), ("slide", "../"+body)])
    put("ppt/presentation.xml",
        f'<p:presentation {NS}><p:sldMasterIdLst>'
        '<p:sldMasterId id="2147483648" r:id="rId1"/></p:sldMasterIdLst>'
        '<p:notesMasterIdLst><p:notesMasterId r:id="rId2"/></p:notesMasterIdLst>'
        f'<p:sldIdLst>{"".join(ids)}</p:sldIdLst>'
        f'<p:sldSz cx="{emu(WIDTH)}" cy="{emu(HEIGHT)}" type="screen16x9"/>'
        f'<p:notesSz cx="{emu(540)}" cy="{emu(720)}"/>'
        '<p:defaultTextStyle/></p:presentation>', STYLE+"presentationml.presentation.main+xml", links)
    overrides = "".join(f'<Override PartName="/{k}" ContentType="{v}"/>' for k, v in kinds.items())
    data["[Content_Types].xml"] = (
        START+f'<Types xmlns="{BASE}/content-types">'
        '<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>'
        '<Default Extension="xml" ContentType="application/xml"/>'
        '<Default Extension="png" ContentType="image/png"/>'+overrides+'</Types>')
    blob = BytesIO()
    with ZipFile(blob, mode="w", compression=ZIP_DEFLATED) as out:
        for name, content in sorted(data.items()):
            out.writestr(ZipInfo(name, (2026, 12, 15, 0, 0, 0)), content,
                         compress_type=ZIP_DEFLATED, compresslevel=7)
    result = blob.getvalue()
    check(result, pages)
    return result


def check(blob, pages):
    """Resolve every package relationship and round-trip the narrative."""
    with ZipFile(BytesIO(blob)) as book:
        names = set(book.namelist())
        if book.testzip() is not None or len(names) != len(book.infolist()):
            raise ValueError("corrupt archive")
        xml = {}
        for name in names:
            if name.endswith(".png"):
                if not book.read(name).startswith(b"\x89PNG\r\n\x1a\n"):
                    raise ValueError("bad figure")
                continue
            doc = ET.fromstring(book.read(name))
            xml[name] = doc
            if name.endswith(".rels"):
                for item in doc:
                    if "TargetMode" in item.attrib:
                        raise ValueError("link outside the archive")
                    root = str(PurePosixPath(name).parent.parent)
                    dest = posixpath.normpath(posixpath.join(root, item.attrib["Target"]))
                    if dest not in names:
                        raise ValueError(("missing part", name, dest))
        for name, doc in xml.items():
            known = {e.attrib["Id"] for e in xml.get(_relations(name), ())}
            for element in doc.iter():
                for key, ref in element.attrib.items():
                    if key.startswith("{"+R+"}") and ref not in known:
                        raise ValueError("missing relationship "+ref)
        for i, p in enumerate(pages, 1):
            for kind, expected in (("slides/slide", tuple(t.value for t in p.labels)),
                                   ("notesSlides/notesSlide", p.notes)):
                node = xml[f"ppt/{kind}{i}.xml"]
                words = tuple(t.text for t in node.iter("{"+A+"}t"))
                if words != expected:
                    raise ValueError(("incomplete presentation text", kind, i))
