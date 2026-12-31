#!/usr/bin/env python3
"""Six-format export of figure panels.

Every panel and every assembled page leaves as STEM.{pdf,svg,eps,ai,tif,png} plus the sidecar STEM.panel.json:
  .pdf  vector.  Python: matplotlib (pdf.fonttype 42, the master).  R: CairoSVG from the svglite SVG.  Page: PyMuPDF 1:1.
  .svg  vector, live text.  Python: matplotlib (svg.fonttype none).  R: svglite (the master).  Page: nested panel SVGs.
  .eps  vector.  Python: matplotlib PS backend (Type 42 Arial).  R and page: CairoSVG from the SVG.
  .ai   byte-identical copy of the PDF (PDF-compatible .ai).
  .tif  300 dpi RGB, LZW, rendered from the PDF master with MuPDF.
  .png  300 dpi preview.  Python: matplotlib Agg.  R: ragg or MuPDF.  Page: MuPDF.
Sidecar (panel.v1): size in mm, legend boxes in mm (top-left origin, as PDF coordinates), titles found in the panel,
rasterized artists, provenance, sha256 of the six files.
All files are written under a temporary name in the target directory and renamed at the end.

CLI:  python panel_export.py finalize-r STEM [STEM ...] [--png-from-pdf]     (after an R panel was saved by save_panel())
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import os
import shutil
import sys

import numpy as np

SIX = ("pdf", "svg", "eps", "ai", "tif", "png")


def _tmp(path: str) -> str:
    d, b = os.path.split(path)
    return os.path.join(d, f".{b}.tmp{os.getpid()}")


def sha256(p: str) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def atomic_write_text(path: str, text: str) -> None:
    t = _tmp(path)
    with open(t, "w", encoding="utf-8") as fh:
        fh.write(text)
    os.replace(t, path)


def atomic_copy(src: str, dst: str) -> None:
    t = _tmp(dst)
    shutil.copyfile(src, t)
    os.replace(t, dst)


def render_pdf(pdf: str, dpi: float, page: int = 0) -> np.ndarray:
    import fitz
    d = fitz.open(pdf)
    pix = d[page].get_pixmap(dpi=int(round(dpi)), alpha=False)
    arr = np.frombuffer(pix.samples, dtype=np.uint8).reshape(pix.height, pix.width, pix.n)[:, :, :3].copy()
    d.close()
    return arr


def write_raster_from_pdf(pdf: str, out: str, fmt: str, dpi: int = 300) -> None:
    """fmt 'TIFF' (LZW) or 'PNG'; MuPDF render of the PDF master, RGB, resolution tag = dpi."""
    from PIL import Image
    im = Image.fromarray(render_pdf(pdf, dpi), "RGB")
    t = _tmp(out)
    if fmt == "TIFF":
        im.save(t, format="TIFF", compression="tiff_lzw", dpi=(dpi, dpi))
    else:
        im.save(t, format="PNG", dpi=(dpi, dpi), optimize=True)
    os.replace(t, out)


def pdf_size_mm(pdf: str) -> tuple[float, float]:
    import fitz
    d = fitz.open(pdf)
    r = d[0].rect
    d.close()
    return r.width * 25.4 / 72.0, r.height * 25.4 / 72.0


def finish(stem: str, side: dict, png_from_pdf: bool = False) -> dict:
    """Write .ai (copy of .pdf) and .tif (MuPDF 300 dpi), optionally .png from the PDF; then the sidecar."""
    pdf = f"{stem}.pdf"
    atomic_copy(pdf, f"{stem}.ai")
    write_raster_from_pdf(pdf, f"{stem}.tif", "TIFF", 300)
    if png_from_pdf:
        write_raster_from_pdf(pdf, f"{stem}.png", "PNG", 300)
    missing = [e for e in SIX if not os.path.exists(f"{stem}.{e}")]
    if missing:
        raise FileNotFoundError(f"{stem}: missing {missing}")
    w, h = pdf_size_mm(pdf)
    side = dict(side)
    side.setdefault("schema", "panel.v1")
    side["stem"] = os.path.basename(stem)
    side["w_mm"], side["h_mm"] = round(w, 3), round(h, 3)
    side["export"] = {"created": _dt.datetime.now().isoformat(timespec="seconds"),
                      "files": {e: {"bytes": os.path.getsize(f"{stem}.{e}"), "sha256": sha256(f"{stem}.{e}")} for e in SIX}}
    atomic_write_text(f"{stem}.panel.json", json.dumps(side, indent=1, ensure_ascii=False) + "\n")
    print(f"[export] {stem} ({w:.1f} x {h:.1f} mm): " + " ".join(f".{e}" for e in SIX) + " .panel.json", flush=True)
    return side


# ---------------------------------------------------------------- Python (matplotlib) panels
def register_legend(fig, x: float, y: float, w: float, h: float, label: str = "manual") -> None:
    """Declare a hand-drawn legend at (x, y) mm from the bottom-left of the canvas."""
    if not hasattr(fig, "_legend_boxes"):
        fig._legend_boxes = []
    fig._legend_boxes.append((float(x), float(y), float(w), float(h), str(label)))


def fig_size_mm(fig) -> tuple[float, float]:
    w_in, h_in = fig.get_size_inches()
    return float(w_in) * 25.4, float(h_in) * 25.4


def python_meta(fig) -> dict:
    """Legend boxes (matplotlib legends, colour bars, registered boxes), titles and rasterized artists."""
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    W, H = fig_size_mm(fig)
    dpi = fig.dpi

    def mm_box(bb):
        return [round(bb.x0 / dpi * 25.4, 3), round(H - bb.y1 / dpi * 25.4, 3),
                round(bb.x1 / dpi * 25.4, 3), round(H - bb.y0 / dpi * 25.4, 3)]

    boxes = []
    legs = list(getattr(fig, "legends", [])) + [ax.get_legend() for ax in fig.axes]
    for leg in legs:
        if leg is not None and leg.get_visible():
            boxes.append({"source": "matplotlib legend", "box": mm_box(leg.get_window_extent(r))})
    for ax in fig.axes:
        if getattr(ax, "_legend_axis", False) or getattr(ax, "_colorbar", None) is not None:
            boxes.append({"source": "colour bar", "box": mm_box(ax.get_tightbbox(r))})
    for (x, y, w, h, lab) in getattr(fig, "_legend_boxes", []):
        boxes.append({"source": f"registered:{lab}", "box": [round(x, 3), round(H - (y + h), 3), round(x + w, 3), round(H - y, 3)]})
    titles = []
    for ax in fig.axes:
        for loc in ("left", "center", "right"):
            t = ax.get_title(loc=loc)
            if t and t.strip():
                titles.append(t.strip())
    st = getattr(fig, "_suptitle", None)
    if st is not None and st.get_text().strip():
        titles.append(st.get_text().strip())
    rast = sorted({type(a).__name__ for a in fig.findobj(lambda o: bool(getattr(o, "get_rasterized", lambda: False)()))})
    return {"w_mm": round(W, 3), "h_mm": round(H, 3), "legend_boxes_mm": boxes, "titles": titles, "rasterized_artists": rast}


def style_problems(fig, lo: float = 5.0, hi: float = 7.0, allow_raster: bool = False) -> list[str]:
    """Text outside the font-size window, partial transparency (artist alpha or RGBA alpha), rasterized artists."""
    import matplotlib as mpl
    bad = []
    for t in fig.findobj(mpl.text.Text):
        if t.get_visible() and t.get_text().strip() and not (lo - 1e-6 <= t.get_fontsize() <= hi + 1e-6):
            bad.append(f"font {t.get_fontsize():.2f} pt: {t.get_text()[:30]!r}")
    for a in fig.findobj(lambda o: hasattr(o, "get_alpha")):
        if not getattr(a, "get_visible", lambda: True)():
            continue
        al = a.get_alpha()
        if al is not None and 0.0 < al < 0.999:
            bad.append(f"alpha {al} on {type(a).__name__}")
        if getattr(a, "get_rasterized", lambda: False)() and not allow_raster:
            bad.append(f"rasterized {type(a).__name__}")
    for c in fig.findobj(mpl.collections.Collection):
        if not c.get_visible():
            continue
        for getter in ("get_facecolors", "get_edgecolors"):
            arr = np.asarray(getattr(c, getter)())
            if arr.ndim == 2 and arr.shape[1] == 4 and np.any((arr[:, 3] > 0) & (arr[:, 3] < 0.999)):
                bad.append(f"RGBA alpha < 1 in {type(c).__name__}.{getter}")
    for p in fig.findobj(mpl.patches.Patch):
        if not p.get_visible():
            continue
        for getter in ("get_facecolor", "get_edgecolor"):
            a = getattr(p, getter)()[3]
            if 0.0 < a < 0.999:
                bad.append(f"RGBA alpha {a:.2f} in {type(p).__name__}.{getter}")
    for ln in fig.findobj(mpl.lines.Line2D):
        if not ln.get_visible():
            continue
        for v in (ln.get_color(), ln.get_markerfacecolor(), ln.get_markeredgecolor()):
            try:
                a = mpl.colors.to_rgba(v)[3]
            except (ValueError, TypeError):
                continue
            if 0.0 < a < 0.999:
                bad.append(f"RGBA alpha {a:.2f} in Line2D")
    return bad


def export_python_panel(fig, name: str, outdir: str, strict: bool = True, provenance: dict | None = None,
                        allow_raster: str | None = None, close: bool = True) -> dict:
    """Write OUTDIR/NAME.{pdf,svg,eps,ai,tif,png} + NAME.panel.json from a matplotlib figure drawn at its final size.

    strict        raise before writing if text is outside 5-7 pt, anything is partially transparent or rasterized
    allow_raster  reason string when a rasterized point cloud is accepted (recorded in the sidecar)
    provenance    e.g. {"script": ..., "data": [...]} (written to the sidecar)
    """
    import matplotlib.pyplot as plt
    os.makedirs(outdir, exist_ok=True)
    if strict:
        bad = style_problems(fig, allow_raster=bool(allow_raster))
        if bad:
            raise AssertionError(f"{name}: style check failed (export aborted, nothing written):\n" + "\n".join(bad[:40]))
    meta = python_meta(fig)
    stem = os.path.join(outdir, name)
    tmps = {e: _tmp(f"{stem}.{e}") for e in ("pdf", "svg", "eps", "png")}
    try:
        fig.savefig(tmps["pdf"], format="pdf", dpi=600, metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(tmps["svg"], format="svg", dpi=600, metadata={"Date": None})
        fig.savefig(tmps["eps"], format="eps", dpi=600)
        fig.savefig(tmps["png"], format="png", dpi=300)
        for e, t in tmps.items():
            os.replace(t, f"{stem}.{e}")
    finally:
        for t in tmps.values():
            if os.path.exists(t):
                os.remove(t)
        if close:
            plt.close(fig)
    side = {"kind": "python", "legend_boxes_mm": meta["legend_boxes_mm"], "titles": meta["titles"],
            "rasterized_artists": meta["rasterized_artists"],
            "raster_allowed": {"reason": allow_raster} if allow_raster else None,
            "provenance": provenance or {}, "strict_export": bool(strict)}
    return finish(stem, side)


# ---------------------------------------------------------------- SVG normalization and SVG -> PDF / EPS
SVGNS = "http://www.w3.org/2000/svg"


def _blend_hex8(m) -> str:
    hx = m.group(1)
    r, g, b, a = int(hx[0:2], 16), int(hx[2:4], 16), int(hx[4:6], 16), int(hx[6:8], 16) / 255.0
    if a <= 0.004:
        return "none"
    return "#%02X%02X%02X" % tuple(int(round(255.0 * (1.0 - a) + c * a)) for c in (r, g, b))


def normalize_sub_svg(root, vb) -> dict:
    """'100%' sizes -> numbers, #RRGGBBAA premixed over white, non-Arial sans families -> Arial, svglite px font sizes,
    explicit fill='none' on svglite primitives (their CSS default, made explicit so every renderer agrees).
    Partial opacity is left as it is.  Returns what was changed."""
    import re
    n = {"hex8_premixed": 0, "font_family_forced": 0, "fill_none_added": 0}
    is_svglite = any((el.get("class") or "") == "svglite" for el in root.iter())
    prim = {f"{{{SVGNS}}}{t}" for t in ("line", "polyline", "polygon", "path", "rect", "circle")}
    for el in root.iter():
        if el.get("width") == "100%":
            el.set("width", f"{vb[2]:.4f}")
        if el.get("height") == "100%":
            el.set("height", f"{vb[3]:.4f}")
        for col_attr in ("fill", "stroke"):
            cv = el.get(col_attr)
            if cv and re.fullmatch(r"#[0-9A-Fa-f]{8}", cv.strip()):
                el.set(col_attr, re.sub(r"#([0-9A-Fa-f]{8})", _blend_hex8, cv.strip()))
                n["hex8_premixed"] += 1
        for attr in ("font-family", "style"):
            val = el.get(attr)
            if val:
                new = re.sub(r"#([0-9A-Fa-f]{8})\b", _blend_hex8, val)
                if new != val:
                    n["hex8_premixed"] += 1
                new2 = re.sub(r"font-family:\s*['\"]?(?:sans|Helvetica|Liberation Sans|DejaVu Sans)[^;'\"]*['\"]?",
                              "font-family: 'Arial'", new)
                if attr == "font-family" and "arial" not in new2.lower():
                    new2 = "Arial"
                if new2 != new:
                    n["font_family_forced"] += 1
                if new2 != val:
                    el.set(attr, new2)
        if is_svglite:
            st = el.get("style") or ""
            if st:
                el.set("style", re.sub(r"font-size:\s*([0-9.]+)px", r"font-size: \1", st))
            if el.tag in prim and "fill" not in el.attrib and not re.search(r"(?:^|;\s*)fill\s*:", st):
                el.set("fill", "none")
                n["fill_none_added"] += 1
    return n


def fix_eps_hires_bbox(path: str, w_pt: float, h_pt: float) -> None:
    """Cairo writes an integer %%BoundingBox only; add %%HiResBoundingBox."""
    import re
    eps = open(path, "rb").read()
    if b"%%HiResBoundingBox:" in eps:
        return
    m_bb = re.search(rb"%%BoundingBox:\s*0\s+0\s+(\d+)\s+(\d+)", eps)
    bb_h = float(m_bb.group(2)) if m_bb else h_pt
    hires = f"%%HiResBoundingBox: 0.0000 {max(0.0, bb_h - h_pt):.4f} {w_pt:.4f} {bb_h:.4f}\n".encode("ascii")
    eps = re.sub(rb"(%%BoundingBox:\s*[^\r\n]+\r?\n)", lambda m: m.group(1) + hires, eps, count=1)
    with open(path, "wb") as fh:
        fh.write(eps)


def svg_to_pdf_eps(svg: str, stem: str) -> None:
    """STEM.pdf and STEM.eps from an SVG with CairoSVG (temporary names, renamed at the end)."""
    import cairosvg
    t_pdf, t_eps = _tmp(f"{stem}.pdf"), _tmp(f"{stem}.eps")
    try:
        cairosvg.svg2pdf(url=svg, write_to=t_pdf)
        cairosvg.svg2eps(url=svg, write_to=t_eps)
        w_mm, h_mm = pdf_size_mm(t_pdf)
        fix_eps_hires_bbox(t_eps, w_mm * 72 / 25.4, h_mm * 72 / 25.4)
        os.replace(t_pdf, f"{stem}.pdf")
        os.replace(t_eps, f"{stem}.eps")
    finally:
        for t in (t_pdf, t_eps):
            if os.path.exists(t):
                os.remove(t)


# ---------------------------------------------------------------- R panels
def finalize_r_panel(stem: str, png_from_pdf: bool = False) -> dict:
    """After save_panel() of lynkeus_common.R wrote STEM.svg (svglite master), STEM.png (ragg) and STEM.panel.json:
    normalize the SVG (explicit fills, Arial), make STEM.pdf and STEM.eps from it with CairoSVG, then .ai (= PDF) and the
    300-dpi .tif."""
    from lxml import etree as ET
    need = [f"{stem}.svg", f"{stem}.png", f"{stem}.panel.json"]
    missing = [p for p in need if not os.path.exists(p)]
    if missing:
        raise FileNotFoundError(f"R panel incomplete: {missing}")
    tree = ET.parse(f"{stem}.svg")
    root = tree.getroot()
    vb = [float(v) for v in root.get("viewBox").replace(",", " ").split()]
    log = normalize_sub_svg(root, vb)
    t = _tmp(f"{stem}.svg")
    tree.write(t, xml_declaration=True, encoding="UTF-8")
    os.replace(t, f"{stem}.svg")
    svg_to_pdf_eps(f"{stem}.svg", stem)
    side = json.load(open(f"{stem}.panel.json", encoding="utf-8"))
    side["svg_normalization"] = log
    side["vector_route"] = ("svglite SVG (master) -> CairoSVG -> PDF, EPS; PNG = "
                            + ("MuPDF 300 dpi from the PDF (--png-from-pdf)" if png_from_pdf else "ragg"))
    return finish(stem, side, png_from_pdf=png_from_pdf)


def main(argv: list[str]) -> int:
    if len(argv) >= 2 and argv[0] == "finalize-r":
        flag = "--png-from-pdf" in argv[1:]          # PNG rasterised from the final PDF instead of the ragg preview
        for s in [a for a in argv[1:] if a != "--png-from-pdf"]:
            finalize_r_panel(s[:-4] if s.endswith(".pdf") else s, png_from_pdf=flag)
        return 0
    print(__doc__)
    return 2


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
