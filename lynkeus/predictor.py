"""Lynkeus: embed, annotate and edit cells of the human eye."""
from __future__ import annotations

import contextlib
import json
import os
import warnings
from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd
import torch
from scipy import sparse

from .model import load_encoder
from .perturbation import Perturbation, shift_gene, write_gene, zero_genes
from .reference import LAYERS, Reference
from .text import Text
from .tokenizer import GeneTable, Tokens, tokenize
from .weights import CELL_FILES, FILES, TEXT_FILES, fetch_weights, weights_dir


@contextlib.contextmanager
def _exact_products():
    """TF32 matrix products keep about three decimal digits, less than the displacement of a single-gene edit."""
    before = torch.backends.cuda.matmul.allow_tf32, torch.backends.cudnn.allow_tf32
    torch.backends.cuda.matmul.allow_tf32 = torch.backends.cudnn.allow_tf32 = False
    try:
        yield
    finally:
        torch.backends.cuda.matmul.allow_tf32, torch.backends.cudnn.allow_tf32 = before


class Lynkeus:
    """The pretrained expression encoder with its tokenizer and reference.

        model = Lynkeus.from_pretrained()
        model.embed(adata)                               # major class, fine type, subgroup, states and representation of every cell
        cells = model.tokenize(adata)
        model.perturb(cells, "GRM6").summary()           # the bin of GRM6 set to 0
        model.encode_text("This cell is a retinal bipolar neuron.")

    half   run the encoder in 16-bit precision (bfloat16) on CUDA, as for the atlas and the perturbation library; the default
           is single precision
    """

    def __init__(self, folder: str | os.PathLike, device: str | torch.device | None = None, half: bool = False):
        self.folder = folder = Path(folder)
        self.config = json.loads((folder / "config.json").read_text(encoding="utf-8"))
        self.genes = GeneTable(folder, self.config["pad_token"], self.config["cls_token"])
        self.reference = Reference(folder)
        self.device = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
        self.half = bool(half) and self.device.type == "cuda"
        self.model = load_encoder(folder, self.genes.pad_id, self.device)
        self._text: Text | None = None

    @classmethod
    def from_pretrained(cls, path: str | os.PathLike | None = None, device: str | torch.device | None = None, half: bool = False) -> "Lynkeus":
        """Load the released model from `path`, $LYNKEUS_WEIGHTS, `weights/` of the repository or the user cache; missing files are downloaded."""
        folder = weights_dir(path)
        if any(not (folder / name).exists() for name in FILES):
            fetch_weights(folder)
        return cls(folder, device, half)

    # ------------------------------------------------------------------ input
    @staticmethod
    def _counts(data, genes, layer, gene_column):
        if genes is not None:
            return data, list(genes)
        matrix = data.layers[layer] if layer is not None else data.X
        return matrix, list(data.var[gene_column] if gene_column is not None else data.var_names)

    def _check(self, matrix, symbols) -> None:
        tokens = self.genes.tokens(symbols)
        known = int(np.unique(tokens[tokens >= 0]).size)
        if known == 0:
            raise ValueError("no column is a gene symbol of the model; Lynkeus reads HGNC symbols (see gene_column)")
        if known < 0.5 * self.genes.n_genes:
            warnings.warn(f"only {known:,} of the {self.genes.n_genes:,} genes of the model are among the columns", stacklevel=3)
        head = matrix[:200]
        sample = head.data if sparse.issparse(head) else np.asarray(head).ravel()
        if sample.size and np.any(np.mod(sample, 1) != 0):
            warnings.warn("the matrix holds non-integer values; Lynkeus reads raw counts", stacklevel=3)

    def tokenize(self, data, genes: Iterable[str] | None = None, layer: str | None = None, gene_column: str | None = None,
                 exclude: Iterable[str] | None = None, first_row: int = 0) -> Tokens:
        """Model input of every cell.

        data          AnnData with raw counts in .X or in `layer`, or a cells x genes count matrix together with `genes`
        gene_column   column of .var with the gene symbols (default: the index of .var)
        exclude       genes left out of the input, as if they were not detected (gene-set occlusion)
        """
        matrix, symbols = self._counts(data, genes, layer, gene_column)
        matrix = matrix.tocsr() if sparse.issparse(matrix) else matrix
        self._check(matrix, symbols)
        return tokenize(matrix, symbols, self.genes, self.config["max_genes"], self.config["n_bins"], self.config["seed"], first_row, exclude)

    # ------------------------------------------------------------------ encoder
    @torch.no_grad()
    def encode(self, cells: Tokens, batch_size: int = 32) -> tuple[np.ndarray, np.ndarray]:
        """Representation [cells, 512] (unit length) and programme scores [cells, 19]."""
        g, v = cells.gene_ids, cells.values
        embedding = np.empty((len(g), self.model.d_model), dtype=np.float32)
        programs = np.empty((len(g), self.model.n_programs), dtype=np.float32)
        length = g.shape[1] - np.argmax(g[:, ::-1] != self.genes.pad_id, axis=1)           # last position in use, plus one
        order = np.argsort(length, kind="stable")
        precision = torch.autocast("cuda", dtype=torch.bfloat16) if self.half else contextlib.nullcontext()
        with _exact_products(), precision:
            for start in range(0, len(g), batch_size):
                rows = order[start:start + batch_size]
                width = max(int(length[rows[-1]]), 4)
                out = self.model(torch.from_numpy(g[rows, :width].astype(np.int64)).to(self.device),
                                 torch.from_numpy(v[rows, :width].astype(np.float32)).to(self.device))
                embedding[rows] = out.embedding.float().cpu().numpy()
                programs[rows] = out.programs.float().cpu().numpy()
        return embedding, programs

    def embed(self, adata, layer: str | None = None, gene_column: str | None = None, major_class: str | None = None, vote: bool = False,
              batch_size: int = 32, chunk_size: int = 10000):
        """Encode an AnnData of raw counts and write the readouts into it.

        obsm  X_lynkeus (512-d representation), lynkeus_programs (19 programme scores), lynkeus_states (state readouts of the
              17 programmes with sentences; NaN where a programme is not read in the major class of the cell)
        obs   lynkeus_fine_type (nearest of the 126 fine-type centroids), lynkeus_major_class (the class of that fine type),
              lynkeus_subgroup (nearest subgroup centroid of that class), lynkeus_segment, lynkeus_similarity, lynkeus_margin

        major_class   column of .obs with the major class of every cell, to read fine types, subgroups and states within it
                      (default: the centroid readout)
        vote          read major class, fine type and subgroup by the vote of the 15 nearest reference cells instead (at least
                      9 votes, otherwise left empty), as for the query data sets of the paper; adds obs lynkeus_votes and
                      needs the reference cells (lynkeus fetch --cells)
        """
        matrix, symbols = self._counts(adata, None, layer, gene_column)
        matrix = matrix.tocsr() if sparse.issparse(matrix) else matrix
        self._check(matrix, symbols)
        n, ref = matrix.shape[0], self.reference
        embedding = np.empty((n, self.model.d_model), dtype=np.float32)
        programs = np.empty((n, self.model.n_programs), dtype=np.float32)
        for start in range(0, n, chunk_size):
            cells = tokenize(matrix[start:start + chunk_size], symbols, self.genes, self.config["max_genes"], self.config["n_bins"],
                             self.config["seed"], first_row=start)
            embedding[start:start + chunk_size], programs[start:start + chunk_size] = self.encode(cells, batch_size)
        if vote and major_class is not None:
            raise ValueError("give major_class or vote, not both")
        if vote and any(not (self.folder / name).exists() for name in CELL_FILES):
            fetch_weights(self.folder, cells=True)
        nearest = ref.annotate(embedding, None if major_class is None else adata.obs[major_class].astype(str).to_numpy())
        found = ref.vote(embedding) if vote else nearest
        at = ref.unit_index(found["class"])                                       # -1 where the vote left the major class open
        classes = np.where(at >= 0, np.array(ref.classes, dtype=object)[ref.unit_classes[np.maximum(at, 0)]], None)
        short = dict(zip(ref.units, ref.unit_names)) | {"": None}
        adata.obsm["X_lynkeus"] = embedding
        adata.obsm["lynkeus_programs"] = pd.DataFrame(programs, index=adata.obs_names, columns=ref.programs)
        adata.obsm["lynkeus_states"] = pd.DataFrame(ref.states(embedding, programs, classes), index=adata.obs_names, columns=ref.state_programs)
        adata.obs["lynkeus_major_class"] = pd.Categorical(classes, categories=ref.classes)
        adata.obs["lynkeus_fine_type"] = pd.Categorical([short[u] for u in found["fine_type"]])
        adata.obs["lynkeus_subgroup"] = pd.Categorical([short[u] for u in found["subgroup"]])
        adata.obs["lynkeus_segment"] = pd.Categorical([ref.segments.get(c) for c in classes], categories=list(dict.fromkeys(ref.segments.values())))
        adata.obs["lynkeus_similarity"] = nearest["similarity"]
        adata.obs["lynkeus_margin"] = nearest["margin"]
        if vote:
            adata.obs["lynkeus_votes"] = found["votes"]
        adata.uns["lynkeus_major_class_colors"] = [ref.colors[c] for c in ref.classes]
        return adata

    # ------------------------------------------------------------------ text
    @property
    def text(self) -> Text:
        """The text encoder, fetched and loaded at first use; it also holds the sentences of the major classes and of the states."""
        if self._text is None:
            if any(not (self.folder / name).exists() for name in TEXT_FILES):
                fetch_weights(self.folder, text=True)
            self._text = Text(self.folder, self.device)
        return self._text

    def encode_text(self, sentences: str | Iterable[str], batch_size: int = 64) -> np.ndarray:
        """Representation [sentences, 512] (unit length) of text; its product with a cell representation is their cosine similarity."""
        with _exact_products():
            return self.text.encode(sentences, batch_size)

    # ------------------------------------------------------------------ edits
    def perturb(self, cells: Tokens, gene: str | Iterable[str], *, bins: int | None = None, write: float | None = None,
                layer: str = "class", units=None, batch_size: int = 32) -> Perturbation:
        """Edit one gene in every cell and read the displacement of the representation.

        With no option the bin of the gene is set to 0; a list of genes is set to 0 together.
        bins    move the bin of the gene by `bins` on the scale 1 ... 50
        write   write the gene in at this bin where the input of a cell does not hold it
        layer   layer of the unit each cell is read against: "class", "fine_type" or "subgroup" (centroid readout of the
                unedited cell)
        units   unit id of every cell, in place of the centroid readout
        """
        options = {"bins": bins, "write": write}
        given = [k for k, x in options.items() if x is not None]
        names = [gene] if isinstance(gene, str) else list(gene)
        tokens = self.genes.tokens(names)
        if len(given) > 1:
            raise ValueError("give bins or write, or neither of them to set the gene to 0")
        if len(names) == 0 or (tokens < 0).any():
            raise KeyError(f"not a gene of the model: {[n for n, t in zip(names, tokens) if t < 0]}")
        if given and len(names) > 1:
            raise ValueError(f"{given[0]} takes one gene")
        if layer not in LAYERS:
            raise ValueError(f"layer is one of {LAYERS}")
        pad, n_bins, token = self.genes.pad_id, self.config["n_bins"], int(tokens[0])
        if bins is not None:
            if int(bins) == 0:
                raise ValueError("bins must not be 0")
            label = f"{names[0]} bins {int(bins):+d}"

            def edit(g, v):
                return shift_gene(g, v, token, int(bins), pad, n_bins)
        elif write is not None:
            if not 1 <= float(write) <= n_bins - 1:
                raise ValueError(f"write takes a bin between 1 and {n_bins - 1}")
            label = f"{names[0]} write {float(write):g}"

            def edit(g, v):
                return write_gene(g, v, token, float(write), pad, self.genes.priority)
        else:
            label = f"{names[0]} zero" if len(names) == 1 else f"{len(names)} genes zero"

            def edit(g, v):
                return zero_genes(g, v, tokens, pad)
        rows, new_ids, new_values, compared, replaced = [], [], [], {}, []
        for i in range(len(cells)):
            result = edit(cells.gene_ids[i], cells.values[i])
            if result is not None:
                if result[2] is not None:
                    compared[len(rows)] = result[2]
                rows.append(i)
                new_ids.append(result[0])
                new_values.append(result[1])
                replaced.append(result[3])
        return self._read(label, cells, np.array(rows, dtype=np.int64), new_ids, new_values, compared, layer, units,
                          np.array(replaced, dtype=bool), batch_size)

    def _read(self, label, cells, rows, new_ids, new_values, compared, layer, units, replaced, batch_size) -> Perturbation:
        ref = self.reference
        if len(rows) == 0:
            none = np.zeros(0)
            return Perturbation(label, len(cells), rows, np.zeros(0, dtype=object), np.zeros((0, self.model.d_model), dtype=np.float32), none, none,
                                none, none, none, pd.DataFrame(columns=ref.classes, dtype=float), pd.DataFrame(columns=ref.programs, dtype=float), replaced)
        original, programs_original = self.encode(cells[rows], batch_size)
        before, programs_before = original.copy(), programs_original.copy()
        if compared:                                                              # full cells of a write: the cell without the gene that gave way
            at = np.array(sorted(compared), dtype=np.int64)
            before[at], programs_before[at] = self.encode(Tokens(np.stack([compared[i][0] for i in at]), np.stack([compared[i][1] for i in at])), batch_size)
        after, programs_after = self.encode(Tokens(np.stack(new_ids), np.stack(new_values)), batch_size)
        delta = after.astype(np.float64) - before
        if units is None:
            found = ref.annotate(original)
            units = np.where(found[layer] == "", found["class"], found[layer])
        else:
            units = np.asarray(units, dtype=object)[rows]
        shifts = ref.shifts(delta, units)
        return Perturbation(label, len(cells), rows, units, delta.astype(np.float32), np.linalg.norm(delta, axis=1), shifts["identity_shift"],
                            shifts["class_shift"], shifts["region_shift"], shifts["state_shift"],
                            pd.DataFrame(ref.toward_classes(delta), columns=ref.classes),
                            pd.DataFrame(programs_after.astype(np.float64) - programs_before, columns=ref.programs), replaced)
