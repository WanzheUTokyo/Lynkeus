#!/usr/bin/env python3
"""Map of one lineage of Supplementary Figs. 5-12 and the distributions of the state readouts of its units.

usage:  build_lineage_maps.py <lineage>      Rod | Cone | AC | RGC | MG | HC | OutflowFib | CiliaryEpi

Units    the subgroups of the lineage that pass gate() of atlas_cells.py
Cells    all cells of the units when there are at most 120,000; otherwise 120,000 in proportion to the size of the units, a unit with fewer than
         1,500 cells being taken whole and no unit receiving fewer
Map      cosine 30-nearest-neighbour graph of the 512-dimensional representation, PAGA over the units, UMAP started from the PAGA positions
         (min_dist 0.3) with seeds 1 to 10; the seed is chosen by (1) the share of the cells in the largest connected piece of the printed map,
         to two decimals, (2) the rank correlation between the distances of the unit medians on the map and the PAGA path lengths, (3) the
         lowest seed
Ridges   for every state readout licensed for the lineage, a Gaussian kernel density (Scott's rule) per unit on all its cells, on 256 points
         between the 0.5 and 99.5 percentile of all cells of the units shown, divided by its maximum
Writes maps_lineage/<lineage>/ to the source tables.
"""
from __future__ import annotations

import json
import multiprocessing as mp
import os
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from paths import SOURCE_DATA  # noqa: E402

OUT = SOURCE_DATA / "maps_lineage"
N_MAP, FLOOR, SEEDS = 120_000, 1_500, list(range(1, 11))
T0 = time.time()

def log(*a):
    print(f"[{time.time() - T0:7.1f}s]", *a, flush=True)

def graph(x, identity):
    """AnnData with the 30-nearest-neighbour graph and its PAGA abstraction, and the PAGA connectivities as a table."""
    import anndata as ad
    import scanpy as sc
    a = ad.AnnData(x, obs=pd.DataFrame({"identity": pd.Categorical(identity)}))
    a.obs_names = [str(i) for i in range(a.n_obs)]
    sc.pp.neighbors(a, n_neighbors=30, use_rep="X", metric="cosine", random_state=0)
    sc.tl.paga(a, groups="identity")
    log("neighbour graph and PAGA ready", a.shape)
    return a, pd.DataFrame(a.uns["paga"]["connectivities"].toarray(), a.obs["identity"].cat.categories, a.obs["identity"].cat.categories)

def layout(a, paga_seed, umap_seed):
    """UMAP started from the PAGA positions."""
    import scanpy as sc
    sc.pl.paga(a, plot=False, random_state=paga_seed, threshold=0.01)
    sc.tl.umap(a, min_dist=0.3, spread=1.0, init_pos="paga", random_state=umap_seed)
    return a.obsm["X_umap"].astype(np.float32).copy()

def _layout_worker(arg):
    path, seed = arg
    with open(path, "rb") as fh:
        a = pickle.load(fh)
    return seed, layout(a, seed, seed)

def largest_piece(u, n=400):
    """Share of the cells in the largest connected region of the map: squares of 1/n of the longer side, joined when they touch (also at a corner)."""
    from scipy import ndimage
    span = np.ptp(u, axis=0).max()
    ij = np.minimum(((u - u.min(0)) / span * n).astype(int), n - 1)
    occ = np.zeros((n, n), bool)
    occ[ij[:, 0], ij[:, 1]] = True
    lab, _ = ndimage.label(ndimage.binary_dilation(occ, structure=np.ones((3, 3), bool)), structure=np.ones((3, 3), int))
    return float(np.bincount(lab[ij[:, 0], ij[:, 1]]).max() / len(u))

def score(u, grp, con):
    from scipy.sparse.csgraph import shortest_path
    from scipy.stats import spearmanr
    k = list(con.index)
    radius = np.sqrt(((u - u.mean(0)) ** 2).sum(1).mean())
    med = np.array([np.median(u[grp == x], 0) for x in k])
    d = pd.DataFrame(np.linalg.norm(med[:, None] - med[None], axis=2) / radius, k, k)
    w = np.maximum(con.to_numpy(), con.to_numpy().T)
    g = shortest_path(np.where(w > 0.01, 1 / np.maximum(w, 1e-9), 0), directed=False)
    g[~np.isfinite(g)] = np.nanmax(g[np.isfinite(g)]) * 2 if np.isfinite(g).any() else 1.0
    iu = np.triu_indices(len(k), 1)
    rho = float(spearmanr(d.to_numpy()[iu], g[iu])[0]) if len(iu[0]) >= 3 and np.ptp(g[iu]) > 0 else 0.0
    return {"largest_piece": round(largest_piece(u), 2), "pairs_of_groups": len(iu[0]), "rho": round(rho, 4)}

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

def atomic(df: pd.DataFrame, p: Path, **kw) -> None:
    p.parent.mkdir(parents=True, exist_ok=True)
    t = p.with_name(f".{p.name}.tmp{os.getpid()}")
    df.to_csv(t, sep="\t", index=False, **kw)
    os.replace(t, p)

def main() -> int:
    import atlas_cells as LC
    lin = sys.argv[1]
    cfg = LC.LINEAGES[lin]
    page = int(cfg["sheet"][1:])
    D = OUT / lin
    m = LC.Meta()
    au, units, kind = LC.gate(lin, m)
    cu = LC.cell_unit(lin, m, units, kind)
    labels = list(units.label)
    assert kind == "subgroup" and len(labels) == len(set(labels))
    sel = np.flatnonzero(cu >= 0)
    n_unit = np.bincount(cu[sel], minlength=len(units))
    log(lin, "page", page, "units", len(units), "cells in the units shown", len(sel), "per unit", n_unit.tolist())

    # ---- cells of the map
    q = quotas(n_unit, N_MAP, FLOOR)
    rng = np.random.default_rng(20261219 + page)
    pick = np.sort(np.concatenate([rng.choice(np.flatnonzero(cu == i), int(q[i]), replace=False) if q[i] < n_unit[i] else np.flatnonzero(cu == i) for i in range(len(units))]))
    assert len(pick) == q.sum() == min(len(sel), N_MAP) and len(np.unique(pick)) == len(pick)
    X = np.asarray(np.load(LC.ATL / "clip_ungated_f16.npy", mmap_mode="r")[pick], dtype=np.float32)
    assert X.shape == (len(pick), 512) and np.isfinite(X).all()
    grp = np.array([labels[i] for i in cu[pick]], dtype=object)
    log("cells drawn", len(pick), "donors", len(np.unique(m.donor[pick])), "per unit", q.tolist())

    # ---- graph, PAGA, ten layouts
    a, con = graph(X, grp)
    nn = a.obsp["distances"].tocsr()                                             # 512-d neighbours: share in the same unit
    same_hi = np.array([(grp[nn.indices[nn.indptr[i]:nn.indptr[i + 1]]] == grp[i]).mean() for i in range(a.n_obs)])
    path = f"{os.environ.get('TMPDIR', '/tmp')}/graph_{os.getpid()}.pkl"
    with open(path, "wb") as fh:
        pickle.dump(a, fh)
    threads = os.environ.get("NUMBA_NUM_THREADS")
    os.environ["NUMBA_NUM_THREADS"] = "1"
    with mp.get_context("spawn").Pool(len(SEEDS)) as p:
        us = dict(p.imap_unordered(_layout_worker, [(path, s) for s in SEEDS]))
    os.remove(path)
    if threads:
        os.environ["NUMBA_NUM_THREADS"] = threads
    log("layouts ready", sorted(us))
    t = pd.DataFrame([{"seed": s, **score(us[s], grp, con)} for s in sorted(us)])
    best = int(t.sort_values(["largest_piece", "rho", "seed"], ascending=[False, False, True]).iloc[0].seed)
    t["selected"] = t["seed"] == best
    print(t.to_string(index=False), flush=True)
    u = us[best]
    assert np.isfinite(u).all()

    # ---- 2-d neighbours: share in the same unit (how far the printed map keeps the units apart)
    from sklearn.neighbors import NearestNeighbors
    ix = NearestNeighbors(n_neighbors=16).fit(u).kneighbors(u, return_distance=False)[:, 1:]
    same_2d = (grp[ix] == grp[:, None]).mean(1)

    cells = pd.DataFrame({"tv": pick, "grow": m.tv[pick], "unit": cu[pick], "unit_label": grp, "fine": [m.label_names[i] for i in m.label[pick]],
                          "region": [m.regions[i] for i in m.region[pick]], "study": [m.studies[i] for i in m.study[pick]], "donor_code": m.donor[pick],
                          "split": m.split[pick], "x": np.round(u[:, 0], 4), "y": np.round(u[:, 1], 4)})
    atomic(cells, D / "map_cells.tsv.gz", compression="gzip")
    atomic(t, D / "map_seed_scores.tsv")
    atomic(con.round(6).reset_index(names="unit_label"), D / "map_paga_connectivities.tsv")
    ut = pd.DataFrame({"unit": np.arange(len(units)), "unit_label": labels, "unit_id": list(units.unit_id), "cells_all": n_unit, "cells_in_map": q,
                       "donors_all": [int(len(np.unique(m.donor[cu == i]))) for i in range(len(units))],
                       "same_unit_share_of_30_neighbours_512d": [round(float(same_hi[cu[pick] == i].mean()), 4) for i in range(len(units))],
                       "same_unit_share_of_15_neighbours_2d": [round(float(same_2d[cu[pick] == i].mean()), 4) for i in range(len(units))]})
    atomic(ut, D / "map_units.tsv")
    log("map written; selected seed", best)

    # ---- state readouts of every unit from all its cells
    man = LC.jl(LC.ATL / "export_manifest.json")
    order = list(man["axes_order"])
    axes = LC.licensed_axes(cfg["classes"])
    S = np.load(LC.ATL / "sent_margin_licensed_masked_f16.npy", mmap_mode="r")
    from scipy.stats import gaussian_kde
    dens, summ = [], []
    for ax_ in axes:
        v_all = np.asarray(S[sel, order.index(ax_)], dtype=np.float64)
        ok = np.isfinite(v_all)
        if ok.sum() < 100:
            log("axis", ax_, "no licensed cells in the units shown")
            continue
        lo, hi = np.percentile(v_all[ok], [0.5, 99.5])
        grid = np.linspace(lo, hi, 256)
        for i, name in enumerate(labels):
            v = v_all[(cu[sel] == i) & ok]
            row = {"unit": i, "unit_label": name, "state": ax_, "cells_of_the_unit": int(n_unit[i]), "cells_with_a_licensed_readout": int(len(v))}
            if len(v) >= 20 and np.ptp(v) > 0:
                d = gaussian_kde(v)(grid)
                d = d / d.max()
                dens.append(pd.DataFrame({"unit": i, "unit_label": name, "state": ax_, "x": np.round(grid, 6), "density": np.round(d, 6)}))
                row.update(median=float(np.median(v)), q25=float(np.percentile(v, 25)), q75=float(np.percentile(v, 75)), mean=float(v.mean()))
            summ.append(row)
        log("ridges", ax_, "cells", int(ok.sum()))
    atomic(pd.concat(dens, ignore_index=True), D / "ridge_density_all_cells.tsv")
    atomic(pd.DataFrame(summ), D / "ridge_summary_all_cells.tsv")

    rec = {"lineage": lin, "page": f"SuppFig_{page:02d}", "script": "maps/build_lineage_maps.py",
           "units": len(units), "cells_in_the_units_shown": int(len(sel)), "cells_in_the_map": int(len(pick)), "donors_in_the_map": int(len(np.unique(m.donor[pick]))),
           "rule_cells": f"all cells if <= {N_MAP}; else {N_MAP} in proportion to unit size, no unit below min(size, {FLOOR}); seed {20261219 + page}",
           "graph": "scanpy.pp.neighbors(n_neighbors=30, metric='cosine', random_state=0) on the 512-d representation (clip_ungated_f16.npy)",
           "layout": "scanpy.tl.paga(groups = units); scanpy.tl.umap(min_dist=0.3, spread=1.0, init_pos='paga'), seeds 1-10",
           "seed_rule": "largest_piece (2 decimals) desc, rho desc, seed asc", "selected_seed": best,
           "licensed_state_readouts": axes, "ridges": "gaussian_kde (Scott) on all cells of each unit, 256 points between the 0.5 and 99.5 percentile of all cells of the units shown, divided by the maximum",
           "seconds": round(time.time() - T0, 1)}
    tp = D / f".record.json.tmp{os.getpid()}"
    tp.write_text(json.dumps(rec, indent=1, ensure_ascii=False), encoding="utf-8")
    os.replace(tp, D / "record.json")
    log("done", lin)
    return 0

if __name__ == "__main__":
    sys.exit(main())
