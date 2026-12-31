"""Tokenizer and input edits on synthetic cells (no model files needed)."""
import tempfile
import unittest
from pathlib import Path

import numpy as np
from scipy import sparse

from lynkeus.perturbation import shift_gene, write_gene, zero_genes
from lynkeus.reference import vote
from lynkeus.tokenizer import GeneTable, bin_expression, cell_generator, select_tokens, tokenize

N_COLUMNS, N_GENES, MAX_GENES, N_BINS = 400, 300, 60, 51


def gene_table(folder: Path) -> GeneTable:
    rows = ["token_id\tsymbol\tpriority"]
    for i in range(N_GENES):
        rows.append(f"{i}\tG{i}\t{int(i < 10)}")                            # the model reads 300 genes, the first 10 are priority genes
    rows += [f"{N_GENES}\t<pad>\t0", f"{N_GENES + 1}\t<cls>\t0"]
    (folder / "genes.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    return GeneTable(folder, "<pad>", "<cls>")


class TokenizerTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.genes = gene_table(Path(cls.tmp.name))
        rng = np.random.default_rng(0)
        cls.counts = rng.poisson(0.6, size=(40, N_COLUMNS)).astype(np.float32)
        cls.counts[0] = 0                                                     # an empty cell
        cls.counts[1, :200] += rng.integers(1, 30, size=200)                  # a cell with more genes than fit
        cls.symbols = [f"G{i}" for i in range(N_COLUMNS)]                     # the last 100 columns are genes the model does not read

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def tokens(self, counts=None, symbols=None, **kw):
        return tokenize(self.counts if counts is None else counts, self.symbols if symbols is None else symbols, self.genes, MAX_GENES, N_BINS, 42, **kw)

    def test_layout(self):
        t = self.tokens()
        self.assertEqual(t.gene_ids.shape, (40, MAX_GENES + 1))
        self.assertTrue((t.gene_ids[:, 0] == self.genes.cls_id).all())
        for g, v, c in zip(t.gene_ids, t.values, self.counts):
            n = int((g != self.genes.pad_id).sum()) - 1
            genes = g[1:n + 1]
            self.assertTrue((g[n + 1:] == self.genes.pad_id).all() and (v[n + 1:] == 0).all() and v[0] == 0)
            self.assertTrue((np.diff(genes) > 0).all(), "genes are ordered by token id")
            self.assertTrue((genes < N_GENES).all() and (c[genes] > 0).all(), "only detected genes of the table are read")
            self.assertTrue(((v[1:n + 1] >= 1) & (v[1:n + 1] <= N_BINS - 1)).all())
            self.assertEqual(n, min(MAX_GENES, int((c[:N_GENES] > 0).sum())))
            detected_priority = np.flatnonzero(c[:10] > 0)
            self.assertTrue(np.isin(detected_priority, genes).all(), "priority genes are always kept")

    def test_bins_follow_expression(self):
        t = self.tokens()
        g, v = t.gene_ids[5], t.values[5]
        n = int((g != self.genes.pad_id).sum()) - 1
        c = self.counts[5, g[1:n + 1]]
        self.assertTrue((np.diff(v[1:n + 1][np.argsort(c, kind="stable")]) >= 0).all())

    def test_bins_are_those_of_the_whole_cell(self):
        t = self.tokens()
        g, v, c = t.gene_ids[1], t.values[1], self.counts[1]
        detected = np.flatnonzero(c[:N_GENES] > 0)
        self.assertGreater(detected.size, MAX_GENES, "the cell has more genes than fit")
        whole = dict(zip(detected.tolist(), bin_expression(c[detected], float(c.sum()), N_BINS).tolist()))
        self.assertEqual([whole[int(x)] for x in g[1:]], v[1:].tolist(), "a gene keeps the bin it has among all genes of the cell")

    def test_same_input_whatever_the_matrix(self):
        ref = self.tokens()
        for other in (self.tokens(sparse.csr_matrix(self.counts)), self.tokens(sparse.csc_matrix(self.counts))):
            self.assertTrue(np.array_equal(ref.gene_ids, other.gene_ids) and np.array_equal(ref.values, other.values))
        order = np.random.default_rng(1).permutation(N_COLUMNS)
        shuffled = self.tokens(self.counts[:, order], [self.symbols[i] for i in order])
        self.assertTrue(np.array_equal(ref.gene_ids, shuffled.gene_ids) and np.array_equal(ref.values, shuffled.values), "column order does not matter")
        pieces = [self.tokens(self.counts[a:a + 7], first_row=a) for a in range(0, 40, 7)]
        self.assertTrue(np.array_equal(ref.gene_ids, np.concatenate([p.gene_ids for p in pieces])), "pieces give the same input as the whole")

    def test_repeated_and_unknown_columns(self):
        counts = np.zeros((1, 4), dtype=np.float32)
        counts[0] = [3, 2, 7, 1]
        t = tokenize(counts, ["G5", "G5", "G20", "not a gene"], self.genes, MAX_GENES, N_BINS, 42)
        self.assertEqual(t.gene_ids[0, 1:3].tolist(), [5, 20])                # the two columns of G5 are added up, the unknown column is ignored
        self.assertEqual(t.values[0, 1:3].tolist(), [1.0, 50.0])
        self.assertEqual(self.genes.token("not a gene"), -1)

    def test_exclude(self):
        t = self.tokens(exclude=["G3", "G150"])
        self.assertFalse(np.isin(t.gene_ids, [3, 150]).any())

    def test_seed(self):
        tok = np.arange(250)
        cnt = np.ones(250, dtype=np.float32)
        a = select_tokens(tok, cnt, 250.0, self.genes, cell_generator(42, 7), MAX_GENES, N_BINS)
        b = select_tokens(tok, cnt, 250.0, self.genes, cell_generator(42, 7), MAX_GENES, N_BINS)
        c = select_tokens(tok, cnt, 250.0, self.genes, cell_generator(42, 8), MAX_GENES, N_BINS)
        self.assertTrue(np.array_equal(a[0], b[0]) and not np.array_equal(a[0], c[0]))


class EditTest(unittest.TestCase):
    PAD, CLS = 400, 401

    def cell(self, genes, values, length=8):
        g = np.full(length, self.PAD, dtype=np.int32)
        v = np.zeros(length, dtype=np.float32)
        g[0] = self.CLS
        g[1:len(genes) + 1], v[1:len(genes) + 1] = genes, values
        return g, v

    def test_zero(self):
        g, v = self.cell([3, 7, 9], [10, 20, 30])
        out = zero_genes(g, v, [7], self.PAD)
        self.assertEqual(out[0][:4].tolist(), [self.CLS, 3, 7, 9], "the gene stays in its position")
        self.assertEqual(out[1][:4].tolist(), [0, 10, 0, 30])
        self.assertEqual(zero_genes(g, v, [3, 9, 50], self.PAD)[1][:4].tolist(), [0, 0, 20, 0])
        self.assertIsNone(zero_genes(g, v, [8], self.PAD))
        self.assertEqual(v[2], 20, "the input is not changed")

    def test_bins(self):
        g, v = self.cell([3, 7], [2, 49])
        self.assertEqual(shift_gene(g, v, 3, 2, self.PAD, N_BINS)[1][1], 4.0)
        self.assertEqual(shift_gene(g, v, 7, -6, self.PAD, N_BINS)[1][2], 43.0)
        self.assertEqual(shift_gene(g, v, 7, 1, self.PAD, N_BINS)[1][2], 50.0)
        self.assertIsNone(shift_gene(g, v, 3, -2, self.PAD, N_BINS))          # would leave the scale at the bottom
        self.assertIsNone(shift_gene(g, v, 7, 2, self.PAD, N_BINS))           # and at the top
        self.assertIsNone(shift_gene(g, v, 5, 2, self.PAD, N_BINS))           # not expressed

    def test_write(self):
        priority = np.zeros(402, dtype=bool)
        priority[3] = True
        g, v = self.cell([3, 7], [5, 9])
        out = write_gene(g, v, 20, 35.0, self.PAD, priority)
        self.assertEqual((out[0][3], out[1][3], out[2], out[3]), (20, 35.0, None, False))
        self.assertIsNone(write_gene(g, v, 7, 35.0, self.PAD, priority))
        g, v = self.cell([3, 7, 9], [1, 8, 4], length=4)                      # full cell: the lowest gene outside the priority genes gives way
        out = write_gene(g, v, 20, 35.0, self.PAD, priority)
        self.assertEqual((out[0].tolist(), out[1].tolist(), out[3]), ([self.CLS, 3, 7, 20], [0, 1, 8, 35], True))
        self.assertEqual((out[2][0].tolist(), out[2][1].tolist()), ([self.CLS, 3, 7, self.PAD], [0, 1, 8, 0]), "the cell without the gene that gave way")


class VoteTest(unittest.TestCase):
    def test_vote(self):
        rng = np.random.default_rng(3)
        centres = np.eye(3, 8, dtype=np.float32)
        reference = np.repeat(centres, 20, axis=0) + 0.05 * rng.standard_normal((60, 8)).astype(np.float32)
        labels = np.repeat(["a", "b", "c"], 20)
        query = np.vstack([centres, centres[:1] + centres[1:2]])              # the last cell lies between two groups
        found, share = vote(query, reference, labels, k=15, min_votes=9)
        self.assertEqual(found[:3].tolist(), ["a", "b", "c"])
        self.assertTrue((share[:3] == 1).all())
        self.assertEqual(found[3], "")
        self.assertLess(share[3], 9 / 15)


if __name__ == "__main__":
    unittest.main()
