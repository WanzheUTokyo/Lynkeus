"""Command line: lynkeus fetch | embed | perturb | query."""
from __future__ import annotations

import argparse
import os
import sys

# Tables of the perturbation library (SQLite) behind `lynkeus query`, each with the order of its rows.
LIBRARY = {
    "zero": ("s_zero_effects", "ABS(effect) DESC"),
    "shift": ("s_shift_effects", "ABS(minus2_disp_binexcess) + ABS(plus2_disp_binexcess) DESC"),
    "write": ("s_writein_stats", "ABS(effect) DESC"),
    "toward": ("s_writein_toward_class", "top_dcos_excess DESC"),
    "dose": ("s_dose_summary", "ABS(disp_step_slope) DESC"),
    "programme": ("g_program_effects", "fold_over_null_p95 DESC"),
    "pair": ("p_pair_epistasis", "epistasis_ratio DESC"),
}


def _model(args):
    from .predictor import Lynkeus

    return Lynkeus.from_pretrained(args.weights, args.device, args.half)


def fetch(args) -> None:
    from .weights import fetch_weights

    print(fetch_weights(args.weights, text=args.text, cells=args.cells))


def embed(args) -> None:
    import anndata as ad

    adata = ad.read_h5ad(args.input)
    _model(args).embed(adata, args.layer, args.gene_column, args.major_class, args.vote, args.batch_size)
    adata.write_h5ad(args.output, compression="gzip")
    print(adata.obs["lynkeus_major_class"].value_counts().loc[lambda s: s > 0].to_string())
    print(f"{adata.n_obs:,} cells -> {args.output}")


def perturb(args) -> None:
    import anndata as ad

    adata = ad.read_h5ad(args.input)
    model = _model(args)
    cells = model.tokenize(adata, layer=args.layer, gene_column=args.gene_column)
    result = model.perturb(cells, args.gene if len(args.gene) > 1 else args.gene[0], bins=args.bins, write=args.write, layer=args.unit_layer,
                           batch_size=args.batch_size)
    table = result.frame()
    table.insert(0, "cell_id", adata.obs_names[result.cells].to_numpy())
    table.drop(columns="cell").to_csv(args.output, sep="\t", index=False, float_format="%.6g")
    print(f"{result.edit}: {len(result):,} of {result.n_cells:,} cells edited -> {args.output}")
    if len(result):
        print(result.summary(by="unit").iloc[:, :6].to_string(float_format=lambda x: f"{x:.4g}"))


def query(args) -> None:
    import sqlite3

    import pandas as pd

    database = args.db or os.environ.get("LYNKEUS_PERTURBATION_DB")
    if not database:
        raise SystemExit("give the perturbation library with --db or $LYNKEUS_PERTURBATION_DB")
    table, order = LIBRARY[args.table]
    where, values = [], []
    for column, value in (("broad_name", args.major_class), ("layer", args.unit_layer), ("readout", args.readout), ("perturbation", args.perturbation)):
        if value is not None:
            where.append(f"{column} = ?")
            values.append(value)
    if args.gene is not None:
        where.append("(gene_a = ? OR gene_b = ?)" if args.table == "pair" else "gene = ?")
        values += [args.gene, args.gene] if args.table == "pair" else [args.gene]
    statement = f"SELECT * FROM {table} {'WHERE ' + ' AND '.join(where) if where else ''} ORDER BY {order} LIMIT {int(args.top)}"
    with sqlite3.connect(f"file:{database}?mode=ro", uri=True) as connection:
        try:
            rows = pd.read_sql_query(statement, connection, params=values)
        except (sqlite3.OperationalError, pd.errors.DatabaseError) as error:
            raise SystemExit(f"{table}: {error}") from None
    print(rows.to_string(index=False) if args.output is None else f"{len(rows):,} rows -> {args.output}")
    if args.output is not None:
        rows.to_csv(args.output, sep="\t", index=False)


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="lynkeus", description="Lynkeus: embed, annotate and edit cells of the human eye.")
    sub = parser.add_subparsers(dest="command", required=True)

    def common(p, data: bool = True):
        p.add_argument("--weights", help="folder with the model files (default: $LYNKEUS_WEIGHTS, ./weights of the repository, or the user cache)")
        if data:
            p.add_argument("input", help="AnnData file (.h5ad) with raw counts")
            p.add_argument("-o", "--output", required=True)
            p.add_argument("--layer", help="layer with the raw counts (default: .X)")
            p.add_argument("--gene-column", help="column of .var with the gene symbols (default: the index)")
            p.add_argument("--device", help="cuda or cpu (default: cuda if available)")
            p.add_argument("--half", action="store_true", help="16-bit precision (bfloat16) on CUDA, as for the atlas")
            p.add_argument("--batch-size", type=int, default=32)

    p = sub.add_parser("fetch", help="download the model files")
    common(p, data=False)
    p.add_argument("--text", action="store_true", help="also the text encoder, for Lynkeus.encode_text")
    p.add_argument("--cells", action="store_true", help="also the reference cells of the neighbour vote, for lynkeus embed --vote")
    p.set_defaults(run=fetch)

    p = sub.add_parser("embed", help="representation, major class, fine type, subgroup and states of every cell; writes an .h5ad")
    common(p)
    p.add_argument("--major-class", help="column of .obs with the major class of every cell (default: the centroid readout)")
    p.add_argument("--vote", action="store_true", help="read the identities by the vote of the 15 nearest reference cells (lynkeus fetch --cells)")
    p.set_defaults(run=embed)

    p = sub.add_parser("perturb", help="in silico edit of one gene; writes one row per edited cell (.tsv)")
    common(p)
    p.add_argument("--gene", nargs="+", required=True, help="gene symbol; the bins of several symbols are set to 0 together")
    edit = p.add_mutually_exclusive_group()
    edit.add_argument("--bins", type=int, help="move the bin of the gene by this number of bins (default: set it to 0)")
    edit.add_argument("--write", type=float, help="write the gene in at this bin where the input of a cell does not hold it")
    p.add_argument("--unit-layer", default="class", choices=["class", "fine_type", "subgroup"], help="layer of the unit each cell is read against")
    p.set_defaults(run=perturb)

    p = sub.add_parser("query", help="rows of the perturbation library (SQLite)")
    p.add_argument("table", choices=sorted(LIBRARY), help="zero: one gene set to 0; shift: -2 and +2 bins; write: genes written in; "
                   "toward: the class the cells shift towards after writing in; dose: multi-level rewriting; programme: all members "
                   "of a programme set to 0; pair: two genes set to 0 together")
    p.add_argument("--db", help="the library file (default: $LYNKEUS_PERTURBATION_DB)")
    p.add_argument("--major-class", help="major class, for example BC, Rod or Fibroblast")
    p.add_argument("--unit-layer", choices=["broad", "fine", "subgroup"], help="layer of the unit: major class, published fine type or subgroup")
    p.add_argument("--gene", help="gene symbol")
    p.add_argument("--readout", help="readout of a statistics table, for example zero_within_excess")
    p.add_argument("--perturbation", help="perturbation of a statistics table, for example minus2 or plus4")
    p.add_argument("--top", type=int, default=25, help="number of rows")
    p.add_argument("-o", "--output", help="write the rows to this file (.tsv) instead of printing them")
    p.set_defaults(run=query)

    args = parser.parse_args(argv)
    args.run(args)


if __name__ == "__main__":
    main(sys.argv[1:])
