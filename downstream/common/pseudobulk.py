"""Reader of the donor pseudobulk of the reference atlas (analyses/pseudobulk of the data release).

One folder per grouping (broad: donor x study x region x major class; fine: x published fine type; lynbc: x bipolar subgroup)
holds groups.tsv, one row per group, and matrices.npz, three sparse matrices of groups x gene tokens with one shared pattern.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np


def load_grouping(folder: Path):
    """(groups, matrices): the table of the groups and count_sum, n_detected and log1p_cp10k_sum as scipy CSR matrices."""
    import pandas as pd
    import scipy.sparse as sp

    z = np.load(Path(folder) / "matrices.npz")
    shape = tuple(int(x) for x in z["shape"])
    mats = {k: sp.csr_matrix((z[k], z["indices"], z["indptr"]), shape=shape) for k in ("count_sum", "n_detected", "log1p_cp10k_sum")}
    return pd.read_csv(Path(folder) / "groups.tsv", sep="\t"), mats
