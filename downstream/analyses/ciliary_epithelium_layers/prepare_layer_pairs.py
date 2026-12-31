#!/usr/bin/env python3
"""Non-pigmented against pigmented ciliary epithelium, step 1: pseudobulk pairs of the two layers.

A pair is one donor in one study with both layers, each of at least 20 cells; the samples of a donor, study and class are summed over region labels.
Reads analyses/pseudobulk and writes analyses/ciliary_epithelium_layers/intermediate: c13_counts.tsv.gz, c13_detected.tsv.gz (cells with a count),
c13_meta.tsv.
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
W = DATA / "analyses" / "ciliary_epithelium_layers" / "intermediate"

def main() -> int:
    W.mkdir(parents=True, exist_ok=True)
    df, mats = load_grouping(PSEUDOBULK / "broad")
    genes = pd.read_csv(PSEUDOBULK / "genes.tsv", sep="\t")
    uni = genes[(genes["observed"].astype(str) == "True") & (genes["special"].astype(str) != "True")]
    sym = uni["gene"].astype(str).to_numpy()
    tok = uni["token"].to_numpy(np.int64)
    assert len(set(sym)) == len(sym)
    cnt = mats["count_sum"].tocsc()[:, tok].tocsr()
    det = mats["n_detected"].tocsc()[:, tok].tocsr()                                # cells with a non-zero count
    df = df.reset_index(drop=True)
    df["donor_id"] = df["donor_id"].astype(str)
    cb = df[df["class"].isin(["CB_NPCE", "CB_PCE"])].copy()
    cb["row"] = cb.index.to_numpy()
    agg = cb.groupby(["donor_id", "study", "class"]).agg(n_cells=("n_cells", "sum"), library_size=("library_sum", "sum"),
                                                         rows=("row", list), regions=("region", lambda s: "+".join(sorted(set(s))))).reset_index()
    agg = agg[agg["n_cells"] >= 20]
    have = agg.groupby(["donor_id", "study"])["class"].agg(lambda s: set(s))
    pairs = sorted(k for k, v in have.items() if v == {"CB_NPCE", "CB_PCE"})
    pd_ = pd.DataFrame(pairs, columns=["donor_id", "study"])
    assert not pd_["donor_id"].duplicated().any(), "a donor with pairs in two studies: needs pair blocking"
    u = agg.merge(pd_, on=["donor_id", "study"]).sort_values(["donor_id", "class"]).reset_index(drop=True)
    u["layer"] = u["class"].map({"CB_NPCE": "NPCE", "CB_PCE": "PCE"})
    u["unit"] = u["donor_id"] + "|" + u["study"] + "|" + u["layer"]
    X = np.vstack([np.asarray(cnt[r].sum(axis=0)).ravel() for r in u["rows"]])
    X = np.rint(X).astype(np.int64).T                                               # genes x samples
    assert (np.abs(X.sum(axis=0) - u["library_size"].to_numpy()) / u["library_size"].to_numpy()).max() < 1e-9
    Dn = np.rint(np.vstack([np.asarray(det[r].sum(axis=0)).ravel() for r in u["rows"]])).astype(np.int64).T    # genes x samples
    assert (Dn.max(axis=0) <= u["n_cells"].to_numpy()).all()
    don = pd.read_csv(PSEUDOBULK / "donors.tsv", sep="\t", dtype={"donor_id": str}).set_index("donor_id")
    u["split"] = u["donor_id"].map(don["split"])
    assert u["split"].notna().all() and set(u["split"]) <= {"discovery", "calibration"}, set(u["split"])   # the 98 pre-training + calibration donors
    out = pd.DataFrame(X, index=sym, columns=u["unit"])
    out.index.name = "gene"
    tmp = W / ".c13_counts.tsv.gz.tmp"; out.to_csv(tmp, sep="\t", compression="gzip"); os.replace(tmp, W / "c13_counts.tsv.gz")
    dn = pd.DataFrame(Dn, index=sym, columns=u["unit"]); dn.index.name = "gene"
    tmp = W / ".c13_detected.tsv.gz.tmp"; dn.to_csv(tmp, sep="\t", compression="gzip"); os.replace(tmp, W / "c13_detected.tsv.gz")
    tmp = W / ".c13_meta.tsv.tmp"
    u.drop(columns=["rows"]).rename(columns={"unit": "sample"})[["sample", "donor_id", "study", "layer", "class", "regions", "n_cells", "library_size", "split"]].to_csv(tmp, sep="\t", index=False)
    os.replace(tmp, W / "c13_meta.tsv")
    info = {"n_pairs": int(len(pd_)), "n_samples": int(len(u)), "n_genes": int(len(sym)), "studies": sorted(set(u["study"])),
            "cells": {k: int(v) for k, v in u.groupby("layer")["n_cells"].sum().items()}, "elapsed_sec": round(time.time() - T0, 1)}
    (W / "c13_prepare.json").write_text(json.dumps(info, indent=1))
    print(json.dumps(info), flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
