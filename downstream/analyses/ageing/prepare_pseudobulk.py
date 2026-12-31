#!/usr/bin/env python3
"""Age analysis, step 1: the donor pseudobulk of the reference atlas as one table of genes x samples per major class.

A sample is one donor in one study and one region.  Every gene with at least one count in the 98 reference donors is kept; the filters of
the model are applied in age_model_class.R.  Reads analyses/pseudobulk of the data release and writes analyses/ageing/intermediate/pseudobulk:
counts_<class>.tsv.gz, sample_metadata.tsv, classes.tsv, stats.json.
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
PB = DATA / "analyses" / "ageing" / "intermediate" / "pseudobulk"

POSTERIOR = {"fovea", "macula", "periphery"}

def main() -> int:
    PB.mkdir(parents=True, exist_ok=True)
    df, mats = load_grouping(PSEUDOBULK / "broad")
    genes = pd.read_csv(PSEUDOBULK / "genes.tsv", sep="\t")
    obs = genes["observed"].astype(str) == "True"
    spec = genes["special"].astype(str) == "True"
    uni = genes[obs & ~spec]
    sym = uni["gene"].astype(str).to_numpy()
    assert len(set(sym)) == len(sym), "duplicate gene symbols in the universe"
    tok = uni["token"].to_numpy(np.int64)
    cnt = mats["count_sum"].tocsc()[:, tok].tocsr()
    rest = mats["count_sum"].sum() - cnt.sum()
    assert rest == 0, f"counts outside the gene universe: {rest}"
    don = pd.read_csv(PSEUDOBULK / "donors.tsv", sep="\t", dtype={"donor_id": str})
    meta = df[["donor_id", "study", "region", "class", "n_cells", "library_sum"]].copy()
    meta["donor_id"] = meta["donor_id"].astype(str)
    assert set(meta["donor_id"]) <= set(don["donor_id"])
    meta = meta.merge(don[["donor_id", "age", "sex", "split"]], on="donor_id", how="left", validate="many_to_one")
    assert meta.index.equals(pd.RangeIndex(len(df))) and (meta["donor_id"].to_numpy() == df["donor_id"].astype(str).to_numpy()).all()
    meta["majorclass"] = meta["class"]
    meta["slug"] = meta["class"].str.replace(" ", "_", regex=False)
    meta["sample_id"] = meta["donor_id"] + "|" + meta["study"] + "|" + meta["region"] + "|" + meta["slug"]
    assert not meta["sample_id"].duplicated().any()
    meta["n_studies_in_unit"] = 1
    meta["is_pooled"] = False
    classes = []
    checks = {}
    for cls, idx in meta.groupby("majorclass").groups.items():
        idx = np.asarray(sorted(idx))
        X = cnt[idx].toarray().T                                   # genes x samples
        Xi = np.rint(X)
        assert np.abs(X - Xi).max() < 1e-6, f"non-integer counts in {cls}"
        lib = meta.loc[idx, "library_sum"].to_numpy(np.float64)
        rel = np.abs(Xi.sum(axis=0) - lib) / lib
        assert rel.max() < 1e-9, f"{cls}: column sums differ from the library size of the pseudobulk (max rel {rel.max()})"
        slug = meta.loc[idx[0], "slug"]
        regions = set(meta.loc[idx, "region"])
        seg = "posterior" if regions & POSTERIOR else "anterior"
        out = pd.DataFrame(Xi.astype(np.int64), index=pd.Index(sym, name="gene"), columns=meta.loc[idx, "sample_id"].tolist())
        tt = PB / f".counts_{slug}.tsv.gz.tmp"
        out.to_csv(tt, sep="\t", compression="gzip")
        os.replace(tt, PB / f"counts_{slug}.tsv.gz")
        classes.append({"majorclass": cls, "slug": slug, "segment": seg, "n_units": int(len(idx)),
                        "regions": ";".join(sorted(regions)), "n_cells": int(meta.loc[idx, "n_cells"].sum())})
        checks[cls] = {"units": int(len(idx)), "max_rel_libsize_diff": float(rel.max())}
        print(cls, len(idx), "units", round(time.time() - T0, 1), "s", flush=True)
    cols = ["sample_id", "donor_id", "study", "region", "majorclass", "slug", "n_cells", "library_sum", "age", "sex", "split",
            "n_studies_in_unit", "is_pooled"]
    for nm, d in (("sample_metadata.tsv", meta[cols]), ("classes.tsv", pd.DataFrame(classes).sort_values("majorclass"))):
        tt = PB / f".{nm}.tmp"
        d.to_csv(tt, sep="\t", index=False)
        os.replace(tt, PB / nm)
    st = {"status": "COUNTS_EXPORTED", "n_genes": int(len(sym)), "n_units": int(len(meta)),
          "n_donors": int(meta["donor_id"].nunique()), "n_cells": int(meta["n_cells"].sum()), "checks": checks,
          "elapsed_sec": round(time.time() - T0, 1)}
    tt = PB / ".stats.json.tmp"
    tt.write_text(json.dumps(st, indent=1) + "\n")
    os.replace(tt, PB / "stats.json")
    print(json.dumps({k: v for k, v in st.items() if k != "checks"}), "\ndone", flush=True)
    return 0

if __name__ == "__main__":
    sys.exit(main())
