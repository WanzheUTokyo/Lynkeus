#!/usr/bin/env python3
"""Three UMAP coordinates of the cells of the 15 cell types of Figure 7 (panel h).

Cells    cells of the reference atlas that belong to one of the 21 donors of the communication analysis, to the macula or the periphery, and to one
         of the 15 cell types compared: the major classes Rod, Cone, HC, AC, MG and Astrocyte and the published bipolar types RB, DB4, IMB, GB, DB1,
         DB2, DB3a, DB3b and FMB
Sample   60,000 cells in proportion to the size of the cell types; a type with fewer than 1,500 cells is taken whole and no type gets fewer
Graph    scanpy.pp.neighbors(n_neighbors = 30, metric = "cosine", random_state = 0) on the 512-dimensional representation
Layout   scanpy.tl.umap(n_components = 3, min_dist = 0.3, spread = 1.0, random_state = 0)
Writes maps_fig7/map3d_cells.tsv.gz, map3d_types.tsv and map3d_record.json to the source tables.
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

import anndata as ad  # noqa: E402
import scanpy as sc  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from paths import DATA, SOURCE_DATA  # noqa: E402

REL = DATA
OUT = SOURCE_DATA / "maps_fig7"
N_MAP, FLOOR, SEED = 60_000, 1_500, 20261222
GRP15 = ["Rod", "Cone", "HC", "RB", "DB4", "IMB", "GB", "DB1", "DB2", "DB3a", "DB3b", "FMB", "AC", "MG", "Astrocyte"]
T0 = time.time()

def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)

def quotas(n: np.ndarray, budget: int, floor: int) -> np.ndarray:
    """Cells to draw from every unit: proportional to its size, never fewer than min(size, floor); sums to the budget."""
    n = np.asarray(n, np.int64)
    if n.sum() <= budget:
        return n.copy()
    fixed = np.zeros(len(n), bool)
    q = np.zeros(len(n), np.int64)
    while True:
        q[fixed] = np.minimum(n[fixed], floor)
        rest = budget - q[fixed].sum()
        share = n[~fixed] / n[~fixed].sum() * rest
        low = share < np.minimum(n[~fixed], floor)
        if not low.any():
            f = np.floor(share).astype(np.int64)
            order = np.argsort(-(share - f), kind="stable")[: int(rest - f.sum())]          # largest remainders first
            f[order] += 1
            q[~fixed] = f
            break
        idx = np.flatnonzero(~fixed)[low]
        fixed[idx] = True
    assert q.sum() == budget and (q <= n).all() and (q >= np.minimum(n, floor)).all()
    return q

def main() -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    import atlas_cells as LC
    m = LC.Meta()
    scope = pd.read_csv(REL / "analyses/cell_communication/common_cell_types/data/donor_scope_common21.tsv", sep="\t")
    donors = sorted(scope.donor_id[scope.included.astype(str).str.lower() == "true"])
    nodes = pd.read_csv(REL / "analyses/atlas_first_pass/fig7_cellchat_clean25/nodes.tsv", sep="\t")
    short = dict(zip(nodes.node, nodes.short))
    assert len(donors) == 21 and set(GRP15) <= set(nodes.short)
    code_of = {v: k for k, v in m.donor_id.items()}
    missing = [d for d in donors if d not in code_of]
    assert not missing, f"donors of the design that are not among the atlas donors: {missing}"
    dcode = np.array([code_of[d] for d in donors])
    regs = [str(r).lower() for r in m.regions]
    assert "macula" in regs and "periphery" in regs, regs
    in_reg = np.isin(m.region, [regs.index("macula"), regs.index("periphery")])
    in_don = np.isin(m.donor, dcode)
    # the cell type of every cell: the published type for bipolar cells, the major class otherwise (the groups of the communication analysis)
    bn = m.broad_names
    grp = np.full(len(m.tv), -1, np.int16)
    for g in ("Rod", "Cone", "HC", "AC", "MG", "Astrocyte"):
        grp[m.broad == bn.index(g)] = GRP15.index(g)
    is_bc = m.broad == bn.index("BC")
    entries = json.loads((LC.ART / "label_map_ocular.json").read_text(encoding="utf-8"))["entries"]       # atlas label -> the cell-type term (cl_group) that is the node of the communication analysis
    used = {}
    for code, name in enumerate(m.label_names):
        s = short.get(entries.get(name, {}).get("cl_group"))
        if s in GRP15 and s not in ("Rod", "Cone", "HC", "AC", "MG", "Astrocyte"):
            grp[is_bc & (m.label == code)] = GRP15.index(s)
            used.setdefault(s, []).append(name)
    log("atlas labels of the bipolar types:", used)
    assert set(used) == set(GRP15) - {"Rod", "Cone", "HC", "AC", "MG", "Astrocyte"}, used
    sel = np.flatnonzero(in_don & in_reg & (grp >= 0))
    n_grp = np.bincount(grp[sel], minlength=len(GRP15))
    assert (n_grp > 0).all(), dict(zip(GRP15, n_grp.tolist()))
    log("cells of the 15 cell types in the macula and the periphery of the 21 donors:", len(sel), dict(zip(GRP15, n_grp.tolist())))
    q = quotas(n_grp, N_MAP, FLOOR)
    rng = np.random.default_rng(SEED)
    pick = np.sort(np.concatenate([rng.choice(sel[grp[sel] == i], int(q[i]), replace=False) if q[i] < n_grp[i] else sel[grp[sel] == i] for i in range(len(GRP15))]))
    assert len(pick) == q.sum() == min(len(sel), N_MAP) and len(np.unique(pick)) == len(pick)
    mm = np.load(LC.ATL / "clip_ungated_f16.npy", mmap_mode="r")
    assert mm.shape == (len(m.tv), 512)
    X = np.asarray(mm[pick], dtype=np.float32)
    assert np.isfinite(X).all()
    log("representation read:", X.shape, "donors", len(np.unique(m.donor[pick])), "per cell type", q.tolist())
    a = ad.AnnData(X)
    sc.pp.neighbors(a, n_neighbors=30, metric="cosine", use_rep="X", random_state=0)
    log("neighbour graph")
    sc.tl.umap(a, n_components=3, min_dist=0.3, spread=1.0, random_state=0)
    u = np.asarray(a.obsm["X_umap"], dtype=np.float64)
    assert u.shape == (len(pick), 3) and np.isfinite(u).all()
    log("layout")
    from sklearn.neighbors import NearestNeighbors
    idx = NearestNeighbors(n_neighbors=16).fit(u).kneighbors(u, return_distance=False)[:, 1:]
    lab = grp[pick]
    same = (lab[idx] == lab[:, None]).mean(1)
    cells = pd.DataFrame({"tv": pick, "grow": m.tv[pick], "cell_type": [GRP15[i] for i in lab], "region": [regs[i] for i in m.region[pick]], "donor_code": m.donor[pick],
                          "donor_id": [m.donor_id[int(c)] for c in m.donor[pick]], "split": m.split[pick],
                          "u1": np.round(u[:, 0], 4), "u2": np.round(u[:, 1], 4), "u3": np.round(u[:, 2], 4)})
    t = OUT / f".map3d_cells.tsv.gz.tmp{os.getpid()}"
    cells.to_csv(t, sep="\t", index=False, compression="gzip")
    os.replace(t, OUT / "map3d_cells.tsv.gz")
    ut = pd.DataFrame({"number": np.arange(1, len(GRP15) + 1), "cell_type": GRP15, "cells_all": n_grp, "cells_in_map": q,
                       "donors_in_map": [int(len(np.unique(m.donor[pick][lab == i]))) for i in range(len(GRP15))],
                       "macula_cells_in_map": [int(((lab == i) & (m.region[pick] == regs.index("macula"))).sum()) for i in range(len(GRP15))],
                       "same_type_share_of_15_neighbours": [round(float(same[lab == i].mean()), 4) for i in range(len(GRP15))]})
    t = OUT / f".map3d_types.tsv.tmp{os.getpid()}"
    ut.to_csv(t, sep="\t", index=False)
    os.replace(t, OUT / "map3d_types.tsv")
    rec = {"script": "maps/fig7_umap3d.py", "donors": len(donors), "cell_types": len(GRP15), "cells_selected": int(len(sel)), "cells_in_map": int(len(pick)),
           "regions": {r: int((m.region[pick] == regs.index(r)).sum()) for r in ("macula", "periphery")}, "sample": f"quotas(budget {N_MAP}, floor {FLOOR}), seed {SEED}",
           "graph": "scanpy.pp.neighbors(n_neighbors=30, metric='cosine', random_state=0) on the 512-d representation (clip_ungated_f16.npy)",
           "layout": "scanpy.tl.umap(n_components=3, min_dist=0.3, spread=1.0, random_state=0)", "scanpy": sc.__version__,
           "same_type_share_of_15_neighbours_all_cells": float(same.mean()), "span_of_the_three_coordinates": (u.max(0) - u.min(0)).round(3).tolist(), "seconds": round(time.time() - T0, 1)}
    t = OUT / f".map3d_record.json.tmp{os.getpid()}"
    t.write_text(json.dumps(rec, indent=1))
    os.replace(t, OUT / "map3d_record.json")
    print(json.dumps(rec, indent=1))
    print(ut.to_string(index=False))
    return 0

if __name__ == "__main__":
    sys.exit(main())
