#!/usr/bin/env python3
"""Place the panels of one figure 1:1 on a 180-mm page.    usage: assemble_page.py figN/page.json

Rows are read from page.json.  A panel with "x" / "dy" is put there (mm from the left edge / from the top of its row), so a row
can hold a column of two panels beside a taller one; the others are packed from the left with the gap.
"""
import copy
import hashlib
import json
import shutil
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from page_layout import assemble  # noqa: E402
from paths import DOWNSTREAM, FIGURES  # noqa: E402

SVGNS, XL = "http://www.w3.org/2000/svg", "http://www.w3.org/1999/xlink"


def sha(p) -> str:
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def style(s):
    return {k.strip(): v.strip() for k, v in (x.split(":", 1) for x in (s or "").split(";") if ":" in x)}


def expand_uses(src: Path, dst: Path) -> int:
    """Copy of an SVG with every <use> (matplotlib markers) written out as the element it references."""
    from lxml import etree as ET
    tree = ET.parse(str(src))
    root = tree.getroot()
    ids = {el.get("id"): el for el in root.iter() if el.get("id")}
    n = 0
    for use in list(root.iter(f"{{{SVGNS}}}use")):
        ref = ids[(use.get(f"{{{XL}}}href") or use.get("href"))[1:]]
        x, y = float(use.get("x") or 0), float(use.get("y") or 0)
        tr = " ".join(t for t in (use.get("transform"), f"translate({x:g} {y:g})" if (x or y) else None) if t)
        if ET.QName(ref).localname == "path" and not len(ref):
            new = ET.Element(f"{{{SVGNS}}}path")
            for k, v in ref.attrib.items():
                if k not in ("id", "style"):
                    new.set(k, v)
            st = {**style(use.get("style")), **style(ref.get("style"))}
            for k, v in use.attrib.items():
                if k not in ("x", "y", "width", "height", "style", "transform", "href", f"{{{XL}}}href") and k not in new.attrib:
                    new.set(k, v)
            if st:
                new.set("style", "; ".join(f"{k}: {v}" for k, v in st.items()))
            if tr:
                new.set("transform", tr + (" " + ref.get("transform") if ref.get("transform") else ""))
        else:
            new = ET.Element(f"{{{SVGNS}}}g")
            for k, v in use.attrib.items():
                if k not in ("x", "y", "width", "height", "transform", "href", f"{{{XL}}}href"):
                    new.set(k, v)
            if tr:
                new.set("transform", tr)
            c = copy.deepcopy(ref)
            for el in c.iter():
                el.attrib.pop("id", None)
            new.append(c)
        new.tail = use.tail
        use.getparent().replace(use, new)
        n += 1
    tree.write(str(dst), xml_declaration=True, encoding="UTF-8")
    return n


def main() -> int:
    path = Path(sys.argv[1])
    spec = json.loads(path.read_text(encoding="utf-8"))
    name, gap = spec["name"], float(spec["gap_mm"])
    src = FIGURES / "subpanels" / name
    with tempfile.TemporaryDirectory() as td:
        staging = {}
        for row in spec["rows"]:
            for p in row:
                st = p["stem"]
                for ext in ("pdf", "panel.json"):
                    shutil.copyfile(src / f"{st}.{ext}", f"{td}/{st}.{ext}")
                side = json.loads((src / f"{st}.panel.json").read_text(encoding="utf-8"))
                assert abs(side["w_mm"] - p["w"]) < 0.06 and abs(side["h_mm"] - p["h"]) < 0.06, f"{st} is {side['w_mm']} x {side['h_mm']} mm, page.json says {p['w']} x {p['h']}"
                staging[p["letter"]] = {"source_dir": f"subpanels/{name}", "stem": st, "uses_expanded": expand_uses(src / f"{st}.svg", Path(td) / f"{st}.svg"),
                                        "pdf_sha256": sha(src / f"{st}.pdf"), "svg_sha256": sha(src / f"{st}.svg")}
        rows = [[(p["letter"], p["stem"], p.get("x"), p.get("dy", 0.0)) for p in row] for row in spec["rows"]]
        prov = {"script": "common/assemble_page.py", "spec": str(path.resolve().relative_to(DOWNSTREAM.resolve())), "spec_sha256": sha(path), "staging": staging}
        assemble(name, rows, td, str(FIGURES / spec.get("out", "")), gap_mm=gap, page_w_mm=180.0, provenance=prov)
    return 0


if __name__ == "__main__":
    sys.exit(main())
