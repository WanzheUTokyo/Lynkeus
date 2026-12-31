"""Counts to model input: the detected genes of a cell, each with its expression bin.

Expression is log1p(counts per 10,000), cut into rank-quantile bins (1 ... 50) over all genes of the cell that the model reads;
bin 0 stands for a gene that is not expressed.  A cell enters the model as up to `max_genes` of these genes.  Priority genes
are always kept; when a cell has more genes than fit, the rest is a random subset drawn from a generator seeded by (seed, row),
so a cell at a given row of a matrix always gets the same input.  The bin of a gene is that of the whole cell and does not
depend on the subset drawn.  Genes are ordered by token id, so the result does not depend on the order of the columns.
"""
from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

import numpy as np
import torch
from scipy import sparse


class GeneTable:
    """The genes the model reads: token ids, symbols and the priority genes."""

    def __init__(self, folder: str | Path, pad_token: str, cls_token: str):
        symbols, priority = [], []
        with open(Path(folder) / "genes.tsv", encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                if int(row["token_id"]) != len(symbols):
                    raise ValueError("genes.tsv: token ids must be 0, 1, 2, ...")
                symbols.append(row["symbol"])
                priority.append(row["priority"] == "1")
        self.symbols = symbols
        self.priority = np.array(priority, dtype=bool)
        self.pad_id, self.cls_id = symbols.index(pad_token), symbols.index(cls_token)
        self._token = {s: i for i, s in enumerate(symbols) if i not in (self.pad_id, self.cls_id)}
        self.n_genes = len(self._token)

    def __len__(self) -> int:
        return len(self.symbols)

    def token(self, symbol: str) -> int:
        """Token id of a gene symbol, -1 if the model does not read the gene."""
        return self._token.get(str(symbol).strip(), -1)

    def tokens(self, symbols: Iterable[str]) -> np.ndarray:
        return np.fromiter((self.token(s) for s in symbols), dtype=np.int64)

    def mask(self, symbols: Iterable[str]) -> np.ndarray:
        """Boolean vector over the tokens, true for the given genes."""
        out = np.zeros(len(self), dtype=bool)
        t = self.tokens(symbols)
        out[t[t >= 0]] = True
        return out


@dataclass
class Tokens:
    """Model input of a set of cells: row = [<cls>, genes ..., <pad> ...] and the expression bin of every position."""

    gene_ids: np.ndarray   # int32 [cells, max_genes + 1]
    values: np.ndarray     # float32 [cells, max_genes + 1]

    def __len__(self) -> int:
        return len(self.gene_ids)

    def __getitem__(self, index) -> "Tokens":
        index = [index] if np.isscalar(index) else index
        return Tokens(self.gene_ids[index], self.values[index])


def cell_generator(seed: int, row: int) -> np.random.Generator:
    return np.random.Generator(np.random.PCG64(np.random.SeedSequence([int(seed), int(row)])))


def bin_expression(counts: np.ndarray, total: float, n_bins: int) -> np.ndarray:
    """Rank-quantile bins (1 ... n_bins - 1) of log1p(counts per 10,000) of the genes read from one cell; counts must be positive."""
    if counts.size == 0:
        return np.zeros(0, dtype=np.float32)
    x = np.ascontiguousarray(counts, dtype=np.float32)
    if total > 0:
        x = x * (1e4 / total)
    x = torch.log1p(torch.from_numpy(x)).numpy()          # float32 log1p of torch, bit for bit the input the model expects
    edges = np.quantile(x, np.linspace(0.0, 1.0, n_bins - 1))
    return np.digitize(x, edges).astype(np.float32)


def select_tokens(tokens: np.ndarray, counts: np.ndarray, total: float, genes: GeneTable, rng: np.random.Generator,
                  max_genes: int, n_bins: int, exclude: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Model input of one cell.

    tokens, counts   the detected genes of the cell as token ids and raw counts, one entry per gene
    total            library size of the cell over all of its genes (denominator of counts per 10,000)
    exclude          boolean vector over the tokens; these genes are left out of the input and of the binning, and the
                     denominator stays as it is
    """
    tokens = np.asarray(tokens).astype(np.int64, copy=False)
    counts = np.asarray(counts, dtype=np.float32)
    if exclude is not None and tokens.size:
        keep = ~exclude[tokens]
        tokens, counts = tokens[keep], counts[keep]
    alive = np.flatnonzero((counts > 0) & np.isfinite(counts) & (tokens >= 0) & (tokens < genes.n_genes))
    first = genes.priority[tokens[alive]]
    priority, others = alive[first], alive[~first]
    if priority.size > max_genes:
        priority = priority[rng.permutation(priority.size)[:max_genes]]
    room = max_genes - priority.size
    if others.size > room:
        others = others[rng.permutation(others.size)[:room]] if room > 0 else others[:0]
    chosen = np.sort(np.concatenate([priority, others]))
    n = chosen.size
    gene_ids = np.full(max_genes + 1, genes.pad_id, dtype=np.int32)
    values = np.zeros(max_genes + 1, dtype=np.float32)
    gene_ids[0] = genes.cls_id
    gene_ids[1:n + 1] = tokens[chosen]
    values[1:n + 1] = bin_expression(counts[alive], float(total), n_bins)[np.searchsorted(alive, chosen)]
    return gene_ids, values


def tokenize(counts, symbols: Iterable[str], genes: GeneTable, max_genes: int, n_bins: int, seed: int, first_row: int = 0,
             exclude: Iterable[str] | None = None) -> Tokens:
    """Model input of every row of a cells x genes matrix of raw counts (dense or scipy sparse).

    Columns the model does not read are left out of the input but count towards the library size; columns that name the same
    gene are added up.  `first_row` is the position of the first row in the full data set, so that a data set tokenised in
    pieces gives the same input as in one go.
    """
    column_token = genes.tokens(symbols)
    matrix = counts.tocsr() if sparse.issparse(counts) else sparse.csr_matrix(np.asarray(counts))
    if matrix.shape[1] != column_token.size:
        raise ValueError(f"the matrix has {matrix.shape[1]} columns, {column_token.size} gene symbols were given")
    drop = genes.mask(exclude) if exclude is not None else None
    n = matrix.shape[0]
    gene_ids = np.full((n, max_genes + 1), genes.pad_id, dtype=np.int32)
    values = np.zeros((n, max_genes + 1), dtype=np.float32)
    gene_ids[:, 0] = genes.cls_id
    indptr, indices, data = matrix.indptr, matrix.indices, matrix.data
    for i in range(n):
        a, b = indptr[i], indptr[i + 1]
        cell_counts = data[a:b].astype(np.float32)
        cell_tokens = column_token[indices[a:b]]
        detected = (cell_tokens >= 0) & (cell_counts > 0)
        if not detected.any():
            continue
        total = float(cell_counts[cell_counts > 0].sum(dtype=np.float64))
        unique, inverse = np.unique(cell_tokens[detected], return_inverse=True)
        summed = np.bincount(inverse, weights=cell_counts[detected]).astype(np.float32)
        gene_ids[i], values[i] = select_tokens(unique, summed, total, genes, cell_generator(seed, first_row + i), max_genes, n_bins, drop)
    return Tokens(gene_ids, values)
