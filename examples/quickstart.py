#!/usr/bin/env python3
"""Lynkeus on 285 demo cells of the human eye: annotation, state readouts and in silico edits.

    python examples/quickstart.py [--out DIR] [--device cuda|cpu]

demo_eye_counts.h5ad holds raw counts of 15 cells of each of the 19 major classes, drawn from the public data sets of the
reference atlas, with the labels of the atlas (obs: major_class, fine_type, segment, region).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd

from lynkeus import Lynkeus

HERE = Path(__file__).resolve().parent
SIGNALLING = ["GRM6", "TRPM1", "GPR179", "NYX", "LRIT3"]                          # the ON bipolar signalling complex


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--h5ad", default=HERE / "demo_eye_counts.h5ad", type=Path)
    parser.add_argument("--out", default=HERE / "output", type=Path)
    parser.add_argument("--weights", default=None)
    parser.add_argument("--device", default=None)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)

    model = Lynkeus.from_pretrained(args.weights, args.device)
    adata = ad.read_h5ad(args.h5ad)

    # 1  representation, major class, fine type, subgroup and programme scores
    model.embed(adata)
    obs = adata.obs
    agree = (obs["lynkeus_major_class"].astype(str) == obs["major_class"].astype(str)).mean()
    agree_fine = (obs["lynkeus_fine_type"].astype(str) == obs["fine_type"].astype(str)).mean()
    print(f"{adata.n_obs} cells on {model.device}: major class matches the atlas for {agree:.1%}, fine type for {agree_fine:.1%}")

    # 2  state readouts: one column per programme, read in the major classes in which the programme is licensed
    states = adata.obsm["lynkeus_states"]
    by_class = states.groupby(obs["lynkeus_major_class"], observed=True).mean()
    by_class.to_csv(args.out / "states_by_class.tsv", sep="\t", float_format="%.6g")
    print(f"state readouts: {int(by_class.notna().to_numpy().sum())} class-programme combinations read in these cells")
    adata.write_h5ad(args.out / "demo_embedded.h5ad", compression="gzip")

    # 3  edits of GRM6 in the cells that express it: bin set to 0, lowered and raised by two bins
    cells = model.tokenize(adata)
    edits = [model.perturb(cells, "GRM6", **options) for options in ({}, {"bins": -2}, {"bins": 2})]
    edits.append(model.perturb(cells, SIGNALLING))                              # the five genes of the complex set to 0 together
    edits.append(model.perturb(cells, "NR2E3", write=35))                        # NR2E3 written into the cells that do not hold it
    table = pd.concat([e.summary() for e in edits])
    table.to_csv(args.out / "edits.tsv", sep="\t", float_format="%.6g")
    print(table.iloc[:, :4].to_string(float_format=lambda x: f"{x:.4g}"))
    edits[0].summary(by="unit").to_csv(args.out / "GRM6_zero_by_class.tsv", sep="\t", float_format="%.6g")

    # 4  where the cells move when NR2E3 is written in: change of the similarity to every major class
    toward = edits[-1].toward_classes.groupby(edits[-1].units).mean()
    toward.to_csv(args.out / "NR2E3_write_toward_classes.tsv", sep="\t", float_format="%.6g")
    if "lynkeus:broad:Cone" in toward.index:
        cones = toward.loc["lynkeus:broad:Cone"].sort_values(ascending=False)
        print(f"NR2E3 written into cones: largest gain of similarity towards {cones.index[0]} ({cones.iloc[0]:+.4f})")
    print(f"results in {args.out}")


if __name__ == "__main__":
    main()
