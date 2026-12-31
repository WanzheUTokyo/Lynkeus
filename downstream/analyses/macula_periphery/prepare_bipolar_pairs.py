#!/usr/bin/env python3
"""Macula against periphery in bipolar cells, step 1: pseudobulk pairs and the table that marks genes of neighbouring cell types.

A pair is one donor in one study with a macular and a peripheral sample of bipolar cells, each of at least 20 cells.  A gene is marked as foreign
when a neighbouring retinal class expresses it more than twice as highly as bipolar cells (mean log1p(CP10k) of every cell of the 98 donors).
Reads analyses/pseudobulk and writes analyses/macula_periphery/intermediate.
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

T0 = time.time()
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "common"))
from paths import DATA  # noqa: E402
from pseudobulk import load_grouping  # noqa: E402

PSEUDOBULK = DATA / "analyses" / "pseudobulk"
W = DATA / "analyses" / "macula_periphery" / "intermediate"

PROFILE_CLASSES = ["BC", "RGC", "RPE", "Rod", "Cone", "AC", "HC", "MG", "Astrocyte", "Microglia"]

def main() -> int:
    W.mkdir(parents=True, exist_ok=True)
    df, mats = load_grouping(PSEUDOBULK / "broad")
    genes = pd.read_csv(PSEUDOBULK / "genes.tsv", sep="\t")
    uni = genes[(genes["observed"].astype(str) == "True") & (genes["special"].astype(str) != "True")]
    sym = uni["gene"].astype(str).to_numpy()
    tok = uni["token"].to_numpy(np.int64)
    assert len(set(sym)) == len(sym)
    cnt = mats["count_sum"].tocsc()[:, tok].tocsr()
    lgs = mats["log1p_cp10k_sum"].tocsc()[:, tok].tocsr()
    df = df.reset_index(drop=True)
    df["donor_id"] = df["donor_id"].astype(str)
    bc = df[(df["class"] == "BC") & df["region"].isin(["macula", "periphery"]) & (df["n_cells"] >= 20)].copy()
    bc["row"] = bc.index.to_numpy()
    have = bc.groupby(["donor_id", "study"])["region"].agg(lambda s: set(s))
    pairs = sorted(k for k, v in have.items() if v == {"macula", "periphery"})
    pd_ = pd.DataFrame(pairs, columns=["donor_id", "study"])
    assert not pd_["donor_id"].duplicated().any(), "a donor with pairs in two studies: needs pair blocking"
    u = bc.merge(pd_, on=["donor_id", "study"]).sort_values(["donor_id", "region"]).reset_index(drop=True)
    u["unit"] = u["donor_id"] + "|" + u["study"] + "|" + u["region"]
    X = np.rint(cnt[u["row"].to_numpy()].toarray()).astype(np.int64).T          # genes x units
    lib = u["library_sum"].to_numpy(np.float64)
    assert (np.abs(X.sum(axis=0) - lib) / lib).max() < 1e-9
    don = pd.read_csv(PSEUDOBULK / "donors.tsv", sep="\t", dtype={"donor_id": str}).set_index("donor_id")
    u["sex"] = u["donor_id"].map(don["sex"])
    u["split"] = u["donor_id"].map(don["split"])
    u["library_size"] = lib
    meta = u[["unit", "donor_id", "study", "region", "sex", "split", "n_cells", "library_size"]]
    tt = W / ".c8_bc_pairs_counts.tsv.gz.tmp"
    pd.DataFrame(X, index=pd.Index(sym, name="gene"), columns=meta["unit"].tolist()).to_csv(tt, sep="\t", compression="gzip")
    os.replace(tt, W / "c8_bc_pairs_counts.tsv.gz")
    tt = W / ".c8_bc_pairs_meta.tsv.tmp"
    meta.to_csv(tt, sep="\t", index=False)
    os.replace(tt, W / "c8_bc_pairs_meta.tsv")
    # provenance profiles: mean log1p(CP10k) per class over every cell of the 98 donors
    prof = {}
    for c in PROFILE_CLASSES:
        ii = np.flatnonzero((df["class"] == c).to_numpy())
        assert len(ii), f"class {c} absent"
        prof[c] = np.asarray(lgs[ii].sum(axis=0)).ravel() / df.loc[ii, "n_cells"].sum()
    P = pd.DataFrame(prof, index=pd.Index(sym, name="gene"))
    nb = [c for c in PROFILE_CLASSES if c != "BC"]
    Rr = np.stack([np.log2((P[c].to_numpy() + 1e-3) / (P["BC"].to_numpy() + 1e-3)) for c in nb])
    prov = pd.DataFrame({"gene": sym, "foreign": Rr.max(0) > 1, "best_neighbour": [nb[i] for i in Rr.argmax(0)],
                         "max_log2_over_BC": Rr.max(0)})
    for nm, d in (("c8_class_profiles.tsv.gz", P.reset_index()), ("c8_gene_provenance.tsv.gz", prov)):
        tt = W / f".{nm}.tmp"
        d.to_csv(tt, sep="\t", index=False, compression="gzip")
        os.replace(tt, W / nm)
    st = {"status": "PAIRS_EXPORTED", "n_pairs": len(pairs), "n_units": int(len(meta)),
          "n_genes": int(len(sym)), "pairs_by_study": pd_["study"].value_counts().to_dict(),
          "pairs_by_split": meta.drop_duplicates("donor_id")["split"].value_counts().to_dict(),
          "n_cells_units": int(meta["n_cells"].sum()), "elapsed_sec": round(time.time() - T0, 1)}
    tt = W / ".c8_prepare_stats.json.tmp"
    tt.write_text(json.dumps(st, indent=1) + "\n")
    os.replace(tt, W / "c8_prepare_stats.json")
    print(json.dumps(st), "\ndone", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
