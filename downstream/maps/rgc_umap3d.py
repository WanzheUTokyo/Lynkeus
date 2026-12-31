#!/usr/bin/env python3
"""Three UMAP coordinates of the cells of the retinal ganglion cell lineage map (Fig. 5i).

Cells: the 120,000 cells of the map of Supplementary Fig. 8 (maps_lineage/RGC/map_cells.tsv.gz).  Graph: scanpy.pp.neighbors, cosine, 30 neighbours,
on the 512-dimensional representation.  Layout: scanpy.tl.umap with three components, started from the two coordinates of the map and a third
coordinate of small seeded noise, so that the map of the supplementary figure gains depth.  Writes map3d_cells.tsv.gz and map3d_record.json
next to the map.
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

OUT = SOURCE_DATA / "maps_lineage" / "RGC"
ATL = DATA / "atlas" / "embeddings"
T0 = time.time()
cells = pd.read_csv(OUT / "map_cells.tsv.gz", sep="\t")
tv_rows = np.load(ATL / "trainval_rows.npy")
pick = cells.tv.to_numpy()
assert len(cells) == 120000 and len(np.unique(pick)) == len(pick) and bool((tv_rows[pick] == cells.grow.to_numpy()).all()) and set(cells.split) <= {1, 2}
mm = np.load(ATL / "clip_ungated_f16.npy", mmap_mode="r")
assert mm.shape == (len(tv_rows), 512)
o = np.argsort(pick); X = np.empty((len(pick), 512), np.float32); X[o] = np.asarray(mm[pick[o]], dtype=np.float32)
assert np.isfinite(X).all()
print(f"[{time.time() - T0:6.1f}s] representation read: {X.shape}", flush=True)
a = ad.AnnData(X)
sc.pp.neighbors(a, n_neighbors=30, metric="cosine", use_rep="X", random_state=0)
print(f"[{time.time() - T0:6.1f}s] neighbour graph", flush=True)
rng = np.random.default_rng(20261221)
xy = cells[["x", "y"]].to_numpy(dtype=np.float64)
init = np.c_[xy, rng.normal(0.0, 0.01 * (xy.max(0) - xy.min(0)).mean(), len(xy))]
sc.tl.umap(a, n_components=3, min_dist=0.3, spread=1.0, init_pos=init, random_state=0)
u = np.asarray(a.obsm["X_umap"], dtype=np.float64)
assert u.shape == (len(cells), 3) and np.isfinite(u).all()
print(f"[{time.time() - T0:6.1f}s] layout", flush=True)

# how much of the map of the supplementary figure is kept, and how well the units separate
def same_unit_share(coords, k=15):
    from sklearn.neighbors import NearestNeighbors
    idx = NearestNeighbors(n_neighbors=k + 1).fit(coords).kneighbors(coords, return_distance=False)[:, 1:]
    lab = cells.unit.to_numpy()
    return float((lab[idx] == lab[:, None]).mean())
cc = [float(abs(np.corrcoef(xy[:, i], u[:, j])[0, 1])) for i in range(2) for j in range(3)]
rec = {"script": "maps/rgc_umap3d.py", "cells": int(len(cells)), "donors": int(cells.donor_code.nunique()),
       "units": int(cells.unit.nunique()), "graph": "scanpy.pp.neighbors(n_neighbors=30, metric='cosine', random_state=0) on the 512-d representation (clip_ungated_f16.npy)",
       "layout": "scanpy.tl.umap(n_components=3, min_dist=0.3, spread=1.0, random_state=0), init = the two coordinates of the lineage map + N(0, 1 % of the span), seed 20261221",
       "scanpy": sc.__version__, "same_unit_share_of_15_neighbours": {"two_coordinates_of_the_map": same_unit_share(xy), "three_coordinates": same_unit_share(u)},
       "abs_correlation_of_map_x_y_with_the_three_coordinates": {"x": cc[0:3], "y": cc[3:6]}, "span_of_the_three_coordinates": (u.max(0) - u.min(0)).round(3).tolist(),
       "seconds": round(time.time() - T0, 1)}
out = cells[["tv", "grow", "unit", "unit_label", "fine", "region", "study", "donor_code", "x", "y"]].copy()
out["u1"] = np.round(u[:, 0], 4); out["u2"] = np.round(u[:, 1], 4); out["u3"] = np.round(u[:, 2], 4)
tmp = OUT / ".map3d_cells.tsv.gz.tmp"; out.to_csv(tmp, sep="\t", index=False, compression="gzip"); tmp.rename(OUT / "map3d_cells.tsv.gz")
tmp = OUT / ".map3d_record.json.tmp"; tmp.write_text(json.dumps(rec, indent=1)); tmp.rename(OUT / "map3d_record.json")
print(json.dumps(rec, indent=1))
