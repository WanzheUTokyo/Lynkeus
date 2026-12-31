#!/usr/bin/env python3
"""Draw one figure: render its panels, export them, place them on the page.

usage:  build_figure.py N [--panels a,c] [--no-page]          N = 1 ... 8, or S01 ... S15 for a supplementary figure

figN/page.json (supp/pages/SuppFig_NN.json for a supplementary figure, scripts in supp/) lists the rows of the page; every
panel names its renderer, its size in mm and its position in the row.
  1 render     one process per panel (PANELS=<letter>): R panels with svglite, Python panels with matplotlib
  2 export     figures/subpanels/FigN/FigNx.{pdf,svg,eps,ai,tif,png}; one vector master per panel (R: SVG -> CairoSVG)
  3 assemble   figures/FigN.{...}: panels placed 1:1 on a 180-mm page
Tables are read from $LYNKEUS_SOURCE_DATA (default: source_data/ next to this script) and the output goes to
$LYNKEUS_FIGURES (default: figures/); see common/paths.py.  $RSCRIPT names the R interpreter (default: Rscript).
"""
import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "common"))
from paths import FIGURES  # noqa: E402

RSCRIPT = os.environ.get("RSCRIPT", "Rscript")
T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.1f}s]", *a, flush=True)


def run(cmd, logfile, env=None, limit=1800):
    with open(logfile, "w") as fh:
        try:
            return subprocess.run([str(c) for c in cmd], stdout=fh, stderr=subprocess.STDOUT, env={**os.environ, **(env or {})}, timeout=limit).returncode
        except subprocess.TimeoutExpired:
            fh.write("\nTIMEOUT\n")
            return 124


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("figure", help="1 ... 8, or S01 ... S15")
    ap.add_argument("--panels", default="", help="letters of the panels to draw, e.g. a,c (default: all)")
    ap.add_argument("--no-page", action="store_true", help="draw the panels only")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args()
    supp = a.figure.startswith("S")
    d = HERE / "supp" if supp else HERE / f"fig{a.figure}"
    page = d / "pages" / f"SuppFig_{a.figure[1:]}.json" if supp else d / "page.json"
    spec = json.loads(page.read_text(encoding="utf-8"))
    name = spec["name"]
    panels = [p for row in spec["rows"] for p in row]
    pick = [p for p in panels if not a.panels or p["letter"] in a.panels.split(",")]
    out = FIGURES / "subpanels" / name
    out.mkdir(parents=True, exist_ok=True)
    logs = Path(tempfile.mkdtemp(prefix=f"{name}_"))

    def one(p):
        t, lg, stem = time.time(), logs / f"{p['stem']}.log", out / p["stem"]
        if p.get("script") is None:                                              # artwork that is not drawn by a script
            for ext in ("pdf", "svg", "panel.json"):
                shutil.copyfile(d / "artwork" / f"{p['stem']}.{ext}", f"{stem}.{ext}")
            return p, 0, 0.0
        r_panel = p["script"].endswith(".R")
        rc = run([RSCRIPT if r_panel else sys.executable, d / p["script"]], lg, {"PANELS": p["letter"], "LYNKEUS_FIGURE": name})
        if rc == 0 and r_panel:
            rc = run([sys.executable, HERE / "common" / "panel_export.py", "finalize-r", stem, "--png-from-pdf"], logs / f"{p['stem']}.export.log")
        return p, rc, time.time() - t

    bad = []
    with ThreadPoolExecutor(a.workers) as ex:
        for p, rc, sec in ex.map(one, pick):
            log(f"{p['stem']}: {'ok' if rc == 0 else 'FAILED'} ({sec:.0f} s)")
            if rc:
                bad.append(p["stem"])
                for f in (logs / f"{p['stem']}.log", logs / f"{p['stem']}.export.log"):
                    if f.exists():
                        print("   " + "\n   ".join(f.read_text(errors="replace").splitlines()[-14:]), flush=True)
    if bad:
        log("render failures:", bad, "| logs in", logs)
        return 1
    if not a.no_page:
        rc = run([sys.executable, HERE / "common" / "assemble_page.py", page], logs / f"{name}.page.log")
        print((logs / f"{name}.page.log").read_text(errors="replace")[-2500:], flush=True)
        if rc:
            return rc
    shutil.rmtree(logs, ignore_errors=True)
    log("finished")
    return 0


if __name__ == "__main__":
    sys.exit(main())
