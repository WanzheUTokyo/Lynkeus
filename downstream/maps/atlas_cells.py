"""Cells and units of the reference atlas, as the map scripts read them from the data release.

Meta          one row per cell of the 98 reference donors: major class, donor, study, region, published fine type, subgroup
gate()        the subgroups of a lineage that are shown: not carried by one study (largest share of one study above 0.70 with an enrichment above 4
              over the class), at least two studies with 20 cells or more, at least 15 donors; with fewer than three such subgroups the
              published fine types are the units
cell_unit()   the unit of every cell
licensed_axes()   the state readouts licensed for the classes of a lineage
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from paths import DATA  # noqa: E402

ATL = DATA / "atlas" / "embeddings"
SUP = DATA / "perturbation_library" / "units_and_cell_pool"
RM = DATA / "atlas" / "corpus" / "rowmeta"
ART = DATA / "atlas" / "corpus"
LINEAGES = {
    "Rod": {"sheet": "S5", "classes": ["Rod"], "segment": "posterior", "title": "Rod photoreceptors"},
    "Cone": {"sheet": "S6", "classes": ["Cone"], "segment": "posterior", "title": "Cone photoreceptors"},
    "AC": {"sheet": "S7", "classes": ["AC"], "segment": "posterior", "title": "Amacrine cells"},
    "RGC": {"sheet": "S8", "classes": ["RGC"], "segment": "posterior", "title": "Retinal ganglion cells"},
    "MG": {"sheet": "S9", "classes": ["MG"], "segment": "posterior", "title": "Müller glia"},
    "RPE": {"sheet": "S10", "classes": ["RPE"], "segment": "posterior", "title": "Retinal pigment epithelium"},
    "HC": {"sheet": "S10", "classes": ["HC"], "segment": "posterior", "title": "Horizontal cells"},
    "Astrocyte": {"sheet": "S10", "classes": ["Astrocyte"], "segment": "posterior", "title": "Astrocytes"},
    "OutflowFib": {"sheet": "S11", "classes": ["Fibroblast"], "segment": "anterior", "title": "Outflow-pathway fibroblasts"},
    "CiliaryEpi": {"sheet": "S12", "classes": ["CB_NPCE", "CB_PCE"], "segment": "anterior", "title": "Ciliary epithelium"},
}
GATE = {"max_share": 0.70, "enrichment": 4.0, "min_studies_ge20": 2, "min_donors": 15}
DISPLAY_CAP_DEFAULT = 16

def jl(p):
    return json.loads(Path(p).read_text())

def atomic_tsv(df: pd.DataFrame, p: Path) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name(f".{p.name}.tmp{os.getpid()}"); df.to_csv(t, sep="\t", index=False); os.replace(t, p)

def atomic_json(obj, p: Path) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name(f".{p.name}.tmp{os.getpid()}"); t.write_text(json.dumps(obj, indent=1, default=str)); os.replace(t, p)

class Meta:
    """Per trainval cell (3,321,554 rows, the 98 donors): global row, class, donor, study, region, fine label, subgroup unit."""
    def __init__(self):
        self.tv = np.load(ATL / "trainval_rows.npy").astype(np.int64)
        split = np.load(RM / "row_split.npy"); pooled = np.load(RM / "row_is_pooled.npy")
        assert len(self.tv) == 3_321_554 and bool(np.isin(split[self.tv], [1, 2]).all()) and int(pooled[self.tv].sum()) == 0
        self.split = split[self.tv].astype(np.int8)
        self.broad = np.load(RM / "row_broad.npy")[self.tv].astype(np.int16)
        self.donor = np.load(RM / "row_donor.npy")[self.tv].astype(np.int32)
        self.study = np.load(RM / "row_study.npy")[self.tv].astype(np.int16)
        self.region = np.load(RM / "row_region.npy")[self.tv].astype(np.int8)
        self.label = np.load(ART / "labels_ocular.npy")[self.tv].astype(np.int32)
        self.sub = np.load(SUP / "cell_sub_unit_trainval.npy").astype(np.int32)
        assert len(self.sub) == len(self.tv)
        rm = jl(RM / "rowmeta_manifest.json")
        self.studies, self.regions = list(rm["studies"]), list(rm["regions"])
        self.broad_names = list(jl(ATL / "export_manifest.json")["broad_types"]) if "broad_types" in jl(ATL / "export_manifest.json") else None
        if self.broad_names is None:
            self.broad_names = ["Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE", "CB_NPCE", "CB_PCE",
                                "Ciliary_Muscle", "Endothelium", "Fibroblast", "Immune Cell", "Melanocyte", "Pericyte", "Schwann Cell"]
        self.label_names = list(jl(ART / "label_map_ocular.json")["code_to_name"])
        self.cat = pd.read_csv(SUP / "unit_catalog.tsv", sep="\t")
        d = pd.read_csv(DATA / "analyses" / "pseudobulk" / "donors.tsv", sep="\t")
        self.donor_id = dict(zip(d.donor_code.astype(int), d.donor_id))

    def class_mask(self, classes):
        codes = [self.broad_names.index(c) for c in classes]       # ValueError if a class name does not resolve
        return np.isin(self.broad, codes)

def gate(lin: str, m: Meta) -> tuple[pd.DataFrame, pd.DataFrame, str]:
    """Returns (audit of every catalogue subgroup of the lineage, display units, unit kind 'subgroup' | 'fine')."""
    cfg = LINEAGES[lin]
    cm = m.class_mask(cfg["classes"])
    st_all = m.study[cm]
    base = pd.Series(st_all).value_counts(normalize=True)
    cat = m.cat
    subs = cat[(cat.layer == "subgroup") & cat.broad_name.isin(cfg["classes"])].copy()
    assert len(subs), f"no catalogue subgroups for {cfg['classes']}"
    rows = []
    for r in subs.itertuples():
        mc = cm & (m.sub == int(r.unit_code))
        nc = int(mc.sum())
        if nc == 0:
            rows.append({"unit_code": int(r.unit_code), "unit_id": r.unit_id, "short_name": r.short_name, "n_cells": 0, "pass": False, "why": "no cells"})
            continue
        us, cs = np.unique(m.study[mc], return_counts=True)
        i = int(np.argmax(cs)); dom = int(us[i]); share = float(cs[i] / nc)
        enr = share / max(float(base.get(dom, 0.0)), 1e-6)
        n20 = int((cs >= 20).sum()); nd = int(len(np.unique(m.donor[mc])))
        why = []
        if share > GATE["max_share"] and enr > GATE["enrichment"]:
            why.append(f"one study {share:.0%} (x{enr:.1f} over class)")
        if n20 < GATE["min_studies_ge20"]:
            why.append(f"{n20} study with >= 20 cells")
        if nd < GATE["min_donors"]:
            why.append(f"{nd} donors")
        ul, ucnt = np.unique(m.label[mc], return_counts=True)
        top = m.label_names[int(ul[np.argmax(ucnt)])]
        rows.append({"unit_code": int(r.unit_code), "unit_id": r.unit_id, "short_name": r.short_name, "top_published": top,
                     "published_purity": float(ucnt.max() / nc), "loso_cross_study_recall": float(r.loso_cross_study_recall),
                     "n_cells": nc, "n_donors": nd, "n_studies_ge20": n20, "dominant_study": m.studies[dom], "max_study_share": round(share, 4),
                     "enrichment_vs_class": round(enr, 3), "pass": not why, "why": "; ".join(why)})
    au = pd.DataFrame(rows).sort_values("n_cells", ascending=False).reset_index(drop=True)
    passed = au[au["pass"]]
    if len(passed) >= 3:
        units = passed[["unit_code", "unit_id", "short_name", "top_published", "n_cells", "n_donors"]].copy()
        kind = "subgroup"
        units["label"] = [s if lin_multi_type(au) is False else f"{s} {t.split('::')[-1]}" for s, t in zip(units.short_name, units.top_published)]
        if len(cfg["classes"]) > 1:                                            # several classes share short names (S01 ...): class + short name
            units["label"] = [f"{u.split(':')[2].replace('CB_', '')} {s}" for u, s in zip(units.unit_id, units.short_name)]
    else:
        fines = cat[(cat.layer == "fine") & cat.broad_name.isin(cfg["classes"])].copy()
        kind = "fine"
        units = pd.DataFrame({"unit_code": fines.unit_code.astype(int), "unit_id": fines.unit_id, "short_name": fines.short_name,
                              "top_published": [u.split(":")[-1].replace("::", ":") for u in fines.unit_id], "n_cells": fines.n_trainval_cells,
                              "n_donors": fines.n_trainval_donors})
        units["label"] = [s.replace("_", " ") for s in units.short_name]
        units = units.sort_values("n_cells", ascending=False)
    units = units.reset_index(drop=True)
    cap = int(os.environ.get("LIN_DISPLAY_CAP", str(DISPLAY_CAP_DEFAULT)))
    if cap > 0 and len(units) > cap:
        au["shown"] = au.unit_code.isin(units.unit_code.head(cap))
        units = units.head(cap).copy()
    units["order"] = np.arange(1, len(units) + 1)
    return au, units, kind

def lin_multi_type(au: pd.DataFrame) -> bool:
    return au["top_published"].nunique() > 1 if "top_published" in au else False

def cell_unit(lin: str, m: Meta, units: pd.DataFrame, kind: str) -> np.ndarray:
    """Per trainval cell: index into `units` (0..k-1) or -1."""
    cfg = LINEAGES[lin]
    cm = m.class_mask(cfg["classes"])
    out = np.full(len(m.tv), -1, dtype=np.int32)
    if kind == "subgroup":
        lut = {int(c): i for i, c in enumerate(units.unit_code)}
        sel = np.flatnonzero(cm)
        out[sel] = [lut.get(int(s), -1) for s in m.sub[sel]]
    else:
        names = [u.split(":", 2)[-1] for u in units.unit_id]             # 'lynkeus:fine:MG::MG' -> 'MG::MG'
        codes = [m.label_names.index(n) for n in names]                    # ValueError if a fine label does not resolve
        for i, c in enumerate(codes):
            out[cm & (m.label == c)] = i
    return out

def licensed_axes(classes) -> list[str]:
    """Tier-A sentence axes licensed for any class of the lineage (export licensed mask, 19 x 19 classes x axes)."""
    man = jl(ATL / "export_manifest.json")
    order = list(man["axes_order"])
    mask = np.load(ATL / "licensed_score_mask_19x19.npy")
    bn = Meta.__dict__  # noqa: F841
    names = ["Rod", "Cone", "BC", "AC", "HC", "RGC", "MG", "Astrocyte", "Microglia", "RPE", "CB_NPCE", "CB_PCE",
             "Ciliary_Muscle", "Endothelium", "Fibroblast", "Immune Cell", "Melanocyte", "Pericyte", "Schwann Cell"]
    out = []
    for c in classes:
        b = names.index(c)
        out += [order[j] for j in range(min(17, len(order))) if bool(mask[b, j])]
    return list(dict.fromkeys(out))
