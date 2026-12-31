"""In silico edits of the model input.

An edit rewrites the expression bin of genes of a cell and leaves every other token, its position and the attention mask as
they are:

    zero       the bin of the gene is set to 0; a list of genes is set to 0 together (programme occlusion)
    bins  k    the bin moves by k on the scale 1 ... 50; cells in which it would leave the scale are not edited
    write b    a gene that is not in the input is written in at bin b (35 in the perturbation library)

The edited and the original input are encoded, and the displacement of the cell representation is read along reference
directions.  These are computations on the model input: they describe how the representation of a cell depends on a gene in
its cellular context, and they are not predictions of the outcome of a knock-out or of over-expression.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Iterable

import numpy as np
import pandas as pd


def _genes(gene_ids: np.ndarray, values: np.ndarray, pad_id: int) -> np.ndarray:
    """Positions of the expressed genes of a cell (position 0 is <cls>)."""
    at = np.flatnonzero((gene_ids != pad_id) & (values > 0))
    return at[at > 0]


def zero_genes(gene_ids: np.ndarray, values: np.ndarray, tokens: Iterable[int], pad_id: int):
    """The cell with the bins of the given genes set to 0, or None if it expresses none of them."""
    at = _genes(gene_ids, values, pad_id)
    hit = at[np.isin(gene_ids[at], np.fromiter(tokens, dtype=np.int64))]
    if hit.size == 0:
        return None
    v = values.copy()
    v[hit] = 0.0
    return gene_ids, v, None, False


def shift_gene(gene_ids: np.ndarray, values: np.ndarray, token: int, bins: int, pad_id: int, n_bins: int):
    """The cell with one gene moved by `bins` bins, or None if the gene is not expressed or the move leaves 1 ... n_bins - 1."""
    at = _genes(gene_ids, values, pad_id)
    hit = at[gene_ids[at] == token]
    if hit.size == 0:
        return None
    new = float(values[hit[0]]) + float(bins)
    if new < 1 or new > n_bins - 1:
        return None
    v = values.copy()
    v[hit[0]] = new
    return gene_ids, v, None, False


def write_gene(gene_ids: np.ndarray, values: np.ndarray, token: int, value: float, pad_id: int, priority: np.ndarray):
    """The cell with a gene written in that its input does not hold, or None if the gene is in the input.

    The gene takes the first free position.  A full cell gives up its lowest gene outside the priority genes (the first of them
    on ties); the cell without that gene is then returned as the input to compare with, and the last element of the result
    tells so.
    """
    if (gene_ids[1:] == token).any():
        return None
    free = np.flatnonzero(gene_ids == pad_id)
    reference = None
    if free.size:
        slot = int(free[0])
    else:
        at = _genes(gene_ids, values, pad_id)
        outside = at[~priority[gene_ids[at]]]
        candidates = outside if outside.size else at
        slot = int(candidates[np.argmin(values[candidates])])
        reference = (gene_ids.copy(), values.copy())
        reference[0][slot], reference[1][slot] = pad_id, 0.0
    g, v = gene_ids.copy(), values.copy()
    g[slot], v[slot] = token, value
    return g, v, reference, reference is not None


@dataclass
class Perturbation:
    """Result of one edit over a set of cells.  All arrays have one row per edited cell.

    cells            row of each edited cell in the input (cells the edit does not apply to are left out)
    units            unit each cell is read against
    delta            displacement of the cell representation, edited minus original
    displacement     its length
    identity_shift   displacement along the identity direction of the unit (the unit against the other units of its major class)
    class_shift      displacement along the direction of the major class
    region_shift     displacement along the regional direction of the major class (posterior segment: macula against periphery)
    state_shift      displacement along the state direction of the major class; NaN where the class has none
    toward_classes   change of the cosine similarity to each of the 19 major classes
    programs         change of the 19 programme scores
    replaced         write: a gene of a full cell gave way, and the cell without it is the input compared with
    """

    edit: str
    n_cells: int
    cells: np.ndarray
    units: np.ndarray
    delta: np.ndarray
    displacement: np.ndarray
    identity_shift: np.ndarray
    class_shift: np.ndarray
    region_shift: np.ndarray
    state_shift: np.ndarray
    toward_classes: pd.DataFrame
    programs: pd.DataFrame
    replaced: np.ndarray = field(default_factory=lambda: np.zeros(0, dtype=bool))

    def __len__(self) -> int:
        return len(self.cells)

    def frame(self) -> pd.DataFrame:
        """One row per edited cell."""
        table = pd.DataFrame({"cell": self.cells, "unit": self.units, "displacement": self.displacement, "identity_shift": self.identity_shift,
                              "class_shift": self.class_shift, "region_shift": self.region_shift, "state_shift": self.state_shift,
                              "replaced": self.replaced})
        return pd.concat([table, self.programs.reset_index(drop=True)], axis=1)

    def summary(self, by=None) -> pd.DataFrame:
        """Mean readouts of the edited cells: over all of them, per unit (by="unit"), or per group
        (by = one label per input cell, for example the donor of every cell)."""
        table = self.frame()
        if by is None:
            group = np.full(len(table), self.edit, dtype=object)
        elif isinstance(by, str) and by == "unit":
            group = table["unit"].to_numpy(dtype=object)
        else:
            group = np.asarray(by, dtype=object)[self.cells]
        values = table.drop(columns=["cell", "unit", "replaced"])
        out = values.groupby(group, sort=True).mean()
        out.insert(0, "cells", values.groupby(group, sort=True).size())
        return out
