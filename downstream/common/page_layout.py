#!/usr/bin/env python3
"""Millimetre-exact 1:1 assembly of a figure page.

Every panel is rendered at its print size and placed 1:1 on a 180-mm page; letters are Arial Bold 8 pt at each panel's
top-left (x + 0.3 mm, baseline y + 2.9 mm); rows are packed left to right with a fixed gap and each row starts below the
tallest panel of the previous row.  A panel can also be given its x position and its offset from the top of the row.
Outputs FIG.{pdf,svg,eps,ai,tif,png} + FIG.panel.json (kind 'figure': page size, rows, panel boxes, gaps, per-panel legend
boxes and titles from the panel sidecars).  Nested panel SVGs are scaled by (w / viewBox width, h / viewBox height) of the
PDF placement, so the SVG and the PDF agree.
"""
from __future__ import annotations

import json
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from panel_export import _tmp, finish, fix_eps_hires_bbox, normalize_sub_svg  # noqa: E402

MM = 72 / 25.4
SVGNS = "http://www.w3.org/2000/svg"
XL = "http://www.w3.org/1999/xlink"
LETTER_DX, LETTER_DY, LETTER_PT = 0.3, 2.9, 8.0


def bold_font() -> str:
    """File of Arial Bold: $LYNKEUS_FONT_DIR/Arial-Bold.ttf if that folder is given, else the installed font."""
    folder = os.environ.get("LYNKEUS_FONT_DIR")
    if folder and os.path.exists(os.path.join(folder, "Arial-Bold.ttf")):
        return os.path.join(folder, "Arial-Bold.ttf")
    from matplotlib import font_manager as fm
    return fm.findfont(fm.FontProperties(family="Arial", weight="bold"), fallback_to_default=False)


def size_mm(path):
    import fitz
    d = fitz.open(path)
    r = d[0].rect
    d.close()
    return r.width / MM, r.height / MM


def _prefix_ids(root, pre):
    """Prefix every id (and every reference to it) so panels can share one document."""
    ids = {el.get("id") for el in root.iter() if el.get("id")}
    for el in root.iter():
        if el.get("id"):
            el.set("id", pre + el.get("id"))
        for att, val in list(el.attrib.items()):
            if att == "id":
                continue
            nv = re.sub(r"url\(#([^)]+)\)", lambda m: f"url(#{pre + m.group(1)})" if m.group(1) in ids else m.group(0), val)
            if att in ("href", f"{{{XL}}}href") and val.startswith("#") and val[1:] in ids:
                nv = "#" + pre + val[1:]
            if nv != val:
                el.set(att, nv)
        if el.tag == f"{{{SVGNS}}}style" and el.text:
            el.text = re.sub(r"#([A-Za-z_][\w-]*)", lambda m: "#" + pre + m.group(1) if m.group(1) in ids else m.group(0), el.text)


def assemble(name: str, rows: list, panel_dir: str, out_dir: str, gap_mm: float = 2.0, page_w_mm: float = 180.0,
             provenance: dict | None = None) -> dict:
    """rows: list of rows; each row a list of (letter, stem) | (letter, stem, x_mm) | (letter, stem, x_mm, dy_mm).
    x_mm None/absent = packed after the previous panel with gap_mm.  Returns the figure sidecar."""
    import fitz
    from lxml import etree as ET
    if not (1.5 - 1e-9 <= gap_mm <= 2.0 + 1e-9):
        raise ValueError(f"gap {gap_mm} mm outside 1.5-2.0 mm")
    os.makedirs(out_dir, exist_ok=True)
    placed, row_info, y = [], [], 0.0
    for ri, row in enumerate(rows):
        hmax, x_next, members = 0.0, 0.0, []
        for it in row:
            letter, stem = it[0], it[1]
            x = it[2] if len(it) > 2 and it[2] is not None else x_next
            dy = it[3] if len(it) > 3 else 0.0
            path = os.path.join(panel_dir, f"{stem}.pdf")
            w, h = size_mm(path)
            members.append(len(placed))
            placed.append({"letter": letter, "stem": stem, "path": path, "x": x, "y": y + dy, "w": w, "h": h})
            hmax = max(hmax, dy + h)
            x_next = x + w + gap_mm
        row_info.append({"index": ri, "y": round(y, 3), "h": round(hmax, 3), "members": members})
        y += hmax + gap_mm
    Ht = y - gap_mm
    for p in placed:
        if p["x"] + p["w"] > page_w_mm + 0.8 or p["y"] + p["h"] > Ht + 0.8:
            raise ValueError(f"{name}: {p['stem']} leaves the page ({p['x'] + p['w']:.1f} x {p['y'] + p['h']:.1f} mm)")
    stem_out = os.path.join(out_dir, name)
    # ---- PDF (PyMuPDF show_pdf_page)
    bold = bold_font()
    doc = fitz.open()
    page = doc.new_page(width=page_w_mm * MM, height=Ht * MM)
    page.draw_rect(page.rect, color=None, fill=(1, 1, 1))
    for p in placed:
        src = fitz.open(p["path"])
        page.show_pdf_page(fitz.Rect(p["x"] * MM, p["y"] * MM, (p["x"] + p["w"]) * MM, (p["y"] + p["h"]) * MM), src, 0)
        src.close()
        if p["letter"]:
            page.insert_text(fitz.Point((p["x"] + LETTER_DX) * MM, (p["y"] + LETTER_DY) * MM), p["letter"], fontsize=LETTER_PT,
                             fontname="ArialBold", fontfile=bold, color=(0, 0, 0))
    t = _tmp(f"{stem_out}.pdf")
    doc.save(t, garbage=4, deflate=True)
    doc.close()
    os.replace(t, f"{stem_out}.pdf")
    # ---- SVG (nested panels, normalized, scaled per axis)
    out = ET.Element(f"{{{SVGNS}}}svg", nsmap={None: SVGNS, "xlink": XL})
    out.set("version", "1.1")
    out.set("width", f"{page_w_mm:g}mm")
    out.set("height", f"{Ht:.3f}mm")
    out.set("viewBox", f"0 0 {page_w_mm:g} {Ht:.3f}")
    bg = ET.SubElement(out, f"{{{SVGNS}}}rect")
    bg.set("id", "background")
    for k, v in (("x", "0"), ("y", "0"), ("width", f"{page_w_mm:g}"), ("height", f"{Ht:.3f}"), ("fill", "#FFFFFF")):
        bg.set(k, v)
    norm_log = {}
    for i, p in enumerate(placed):
        root = ET.parse(os.path.join(panel_dir, f"{p['stem']}.svg")).getroot()
        vb = [float(v) for v in root.get("viewBox").replace(",", " ").split()]
        norm_log[p["stem"]] = normalize_sub_svg(root, vb)
        _prefix_ids(root, f"p{i}_{p['letter'] or 'x'}_")
        g = ET.SubElement(out, f"{{{SVGNS}}}g")
        g.set("id", f"panel_{p['letter']}" if p["letter"] else f"panel_extra_{i}")
        g.set("transform", f"translate({p['x']:.3f},{p['y']:.3f}) scale({p['w'] / vb[2]:.6f},{p['h'] / vb[3]:.6f}) "
                           f"translate({-vb[0]:.3f},{-vb[1]:.3f})")
        if root.get("class"):
            g.set("class", root.get("class"))
        for ch in list(root):
            g.append(ch)
        if p["letter"]:
            tx = ET.SubElement(out, f"{{{SVGNS}}}text")
            tx.text = p["letter"]
            tx.set("id", f"letter_{p['letter']}")
            for k, v in (("x", f"{p['x'] + LETTER_DX:.3f}"), ("y", f"{p['y'] + LETTER_DY:.3f}"), ("font-family", "Arial"),
                         ("font-weight", "bold"), ("font-size", f"{LETTER_PT * 25.4 / 72:.4f}"), ("fill", "#000000")):
                tx.set(k, v)
    t = _tmp(f"{stem_out}.svg")
    ET.ElementTree(out).write(t, xml_declaration=True, encoding="UTF-8")
    os.replace(t, f"{stem_out}.svg")
    # ---- EPS via CairoSVG + HiResBoundingBox
    import cairosvg
    t = _tmp(f"{stem_out}.eps")
    cairosvg.svg2eps(url=f"{stem_out}.svg", write_to=t)
    fix_eps_hires_bbox(t, page_w_mm * MM, Ht * MM)
    os.replace(t, f"{stem_out}.eps")
    # ---- sidecar: layout + panel sidecars
    panels, artwork = [], []
    for p in placed:
        ps = os.path.join(panel_dir, f"{p['stem']}.panel.json")
        s = json.load(open(ps, encoding="utf-8")) if os.path.exists(ps) else {}
        artwork += [[round(p["x"] + b[0], 3), round(p["y"] + b[1], 3), round(p["x"] + b[2], 3), round(p["y"] + b[3], 3)] for b in s.get("artwork_boxes_mm") or []]
        panels.append({"letter": p["letter"], "stem": p["stem"], "x": round(p["x"], 3), "y": round(p["y"], 3),
                       "w": round(p["w"], 3), "h": round(p["h"], 3), "legend_boxes_mm": s.get("legend_boxes_mm", []),
                       "titles": s.get("titles", []), "raster_allowed": s.get("raster_allowed"),
                       "panel_sidecar": os.path.exists(ps)})
    side = {"schema": "panel.v1", "kind": "figure", "gap_mm": gap_mm, "page_w_mm": page_w_mm, "rows": row_info,
            "panels": panels, "artwork_boxes_mm": artwork, "svg_normalization": norm_log, "provenance": provenance or {},
            "raster_allowed": next((p["raster_allowed"] for p in panels if p["raster_allowed"]), None),
            "letter": {"font": "Arial Bold", "pt": LETTER_PT, "dx_mm": LETTER_DX, "baseline_dy_mm": LETTER_DY}}
    side = finish(stem_out, side, png_from_pdf=True)
    print(f"[assembled] {name}: {page_w_mm:g} x {Ht:.1f} mm, {len(placed)} panels, gap {gap_mm} mm", flush=True)
    return side


if __name__ == "__main__":
    print(__doc__)
