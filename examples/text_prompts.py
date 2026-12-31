#!/usr/bin/env python3
"""Text prompts on the 285 demo cells: the sentences of the cell states.

    python examples/text_prompts.py [--device cuda|cpu]

The text encoder is fetched at the first call (lynkeus fetch --text).
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np

from lynkeus import Lynkeus
from lynkeus.reference import LEVELS

HERE = Path(__file__).resolve().parent


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--h5ad", default=HERE / "demo_eye_counts.h5ad", type=Path)
    parser.add_argument("--weights", default=None)
    parser.add_argument("--device", default=None)
    args = parser.parse_args()

    model = Lynkeus.from_pretrained(args.weights, args.device)
    adata = model.embed(ad.read_h5ad(args.h5ad), major_class="major_class")
    cells, ref, text = adata.obsm["X_lynkeus"], model.reference, model.text

    # 1  the state sentences of the licensed combinations give the text representations stored in the reference (16-bit precision)
    pairs = [(c, k) for c in range(len(ref.classes)) for k in range(len(ref.state_programs)) if ref.state_licensed[c, k]]
    sentences = [text.state_sentence(ref.classes[c], ref.state_programs[k], level) for c, k in pairs for level in LEVELS]
    encoded = model.encode_text(sentences).reshape(len(pairs), len(LEVELS), -1)
    stored = np.stack([ref.state_text[c, k] for c, k in pairs])
    print(f"{len(sentences)} state sentences of the {len(pairs)} licensed combinations: smallest cosine to the reference {np.sum(encoded * stored, axis=-1).min():.4f}")

    # 2  a state readout from freshly encoded sentences: similarity to the high sentence minus similarity to the low sentence
    name, program = "Rod", "PHOTOTRANSDUCTION_OUTER_SEGMENT"
    high, low = model.encode_text([text.state_sentence(name, program, "high"), text.state_sentence(name, program, "low")])
    rods = (adata.obs["major_class"].astype(str) == name).to_numpy()
    fresh = cells[rods] @ (high - low)
    stored = adata.obsm["lynkeus_states"].loc[rods, program].to_numpy()
    print(f"{program} in {int(rods.sum())} rods: readout from the sentences against the stored readout, largest difference {np.abs(fresh - stored).max():.1e}")
    print(f"   {text.state_sentence(name, program, 'high')}")


if __name__ == "__main__":
    main()
