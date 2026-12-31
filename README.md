<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="assets/lynkeus_logo_dark.svg">
    <img src="assets/lynkeus_logo_light.svg" alt="Lynkeus" width="420">
  </picture>
</p>

<p align="center"><b>A language-aligned, editable foundation-model atlas of the whole human eye</b></p>

<p align="center"><sub>4.28 M cells &nbsp;·&nbsp; 8 studies &nbsp;·&nbsp; 19 major classes &nbsp;·&nbsp; 126 fine types &nbsp;·&nbsp; 367 perturbation units</sub></p>

<p align="center">
  <a href="https://lynkeusatlas.com/"><img src="https://img.shields.io/badge/atlas-lynkeusatlas.com-A18A48?style=flat-square" alt="Atlas: lynkeusatlas.com"></a>
  <img src="https://img.shields.io/badge/reference-3.32%20M%20cells-2F4858?style=flat-square" alt="3.32 million reference cells">
  <img src="https://img.shields.io/badge/perturbation%20library-367%20units-2F4858?style=flat-square" alt="Perturbation library of 367 units">
  <img src="https://img.shields.io/badge/python-%E2%89%A5%203.10-2F4858?style=flat-square" alt="Python 3.10 or later">
  <img src="https://img.shields.io/badge/PyTorch-%E2%89%A5%202.1-2F4858?style=flat-square" alt="PyTorch 2.1 or later">
  <img src="https://img.shields.io/badge/R-%E2%89%A5%204.4-2F4858?style=flat-square" alt="R 4.4 or later">
  <a href="LICENSE"><img src="https://img.shields.io/badge/license-MIT-2F4858?style=flat-square" alt="MIT License"></a>
</p>

<p align="center">
  <a href="#install">Install</a> &nbsp;·&nbsp;
  <a href="#annotate-embed-and-read-cell-states">Annotate</a> &nbsp;·&nbsp;
  <a href="#read-cells-against-language">Language</a> &nbsp;·&nbsp;
  <a href="#edit-genes-in-silico">Perturb</a> &nbsp;·&nbsp;
  <a href="#command-line-and-the-perturbation-library">Command line</a> &nbsp;·&nbsp;
  <a href="#model">Model</a> &nbsp;·&nbsp;
  <a href="#analyses-and-figures-of-the-paper">Figures</a>
</p>

Lynkeus is an expression–language model of the human eye. Its corpus brings together 4.28 million cells from eight studies of the anterior and posterior segments, and its frozen expression encoder places the 3.32 million cells of 98 reference donors in one 512-dimensional coordinate that is aligned with biological language and can be edited gene by gene. On this coordinate a single model annotates new data without reintegration, reads physiological cell states on a common scale, explains the subgroups within known cell types — among them 28 reproducible subgroups of bipolar cells — and answers how a cell responds when the input of a gene is changed, precomputed for 367 units of the whole eye in a perturbation library of 342 million model computations.

<p align="center">
  <img src="assets/lynkeus_architecture.png" alt="Lynkeus: the whole-eye corpus, expression and text encoders, the shared 512-dimensional space, and inference from expression alone: annotation, subgroups, virtual gene perturbation" width="100%">
</p>

This repository holds the inference code of the model and the code behind the analyses and figures of the paper.

## Explore the atlas online

The atlas can be read without any local computation at **[lynkeusatlas.com](https://lynkeusatlas.com/)**.

| | |
| :-- | :-- |
| **Atlas** | look up a gene, a gene set or a cell type across the 19 major classes, 126 fine types and 222 subgroups; no account is needed and every chart can be downloaded |
| **Analysis** | upload raw counts (`.h5ad`) and read them with the model: annotation, representation and clustering, state readouts, macula–periphery readout, class margins, virtual gene perturbation |
| **API** | read-only access to the tables of the atlas |

## Install

```bash
git clone https://github.com/WanzheUTokyo/Lynkeus.git
cd Lynkeus
pip install -e .
lynkeus fetch            # model files (130 MB) into weights/
lynkeus fetch --text     # optional: the text encoder (446 MB), for text prompts
lynkeus fetch --cells    # optional: 54,527 reference cells (56 MB), for the neighbour vote
```

`lynkeus fetch` checks the SHA-256 of every file. The files and their address are described in [`weights/README.md`](weights/README.md).

## Annotate, embed and read cell states

```python
import anndata as ad
from lynkeus import Lynkeus

model = Lynkeus.from_pretrained()
adata = ad.read_h5ad("eye_counts.h5ad")      # raw UMI counts, gene symbols in .var_names
model.embed(adata)
```

| Written to | Content |
| :-- | :-- |
| `obs["lynkeus_major_class"]` | one of 19 major classes of the anterior and posterior segments |
| `obs["lynkeus_fine_type"]` | one of 126 published fine types |
| `obs["lynkeus_subgroup"]` | one of 222 reproducible subgroups within the major class |
| `obs["lynkeus_segment"]`, `["lynkeus_similarity"]`, `["lynkeus_margin"]` | eye segment, cosine similarity to the chosen fine type, margin over the most similar fine type of another major class |
| `obsm["lynkeus_states"]` | state readouts of 17 functional programmes, each in the major classes in which it is licensed (57 combinations) |
| `obsm["lynkeus_programs"]` | 19 functional programme scores |
| `obsm["X_lynkeus"]` | 512-dimensional cell representation |

No classifier is trained and no data set is reintegrated. Identities are read in the fixed representation in one of two ways:

| Readout | Call | Rule |
| :-- | :-- | :-- |
| Centroids | `model.embed(adata)` | the nearest of the 126 fine-type centroids gives fine type and major class; the nearest subgroup centroid of that class gives the subgroup |
| Neighbour vote | `model.embed(adata, vote=True)` | the 15 nearest reference cells vote, first on the major class, then within it; fewer than 9 votes leave a cell undetermined, as for the query data sets of the paper |

A state readout is the similarity of a cell to the sentence of the high state minus its similarity to the sentence of the low state, *s* = cos(**z**, **t**<sub>high</sub>) − cos(**z**, **t**<sub>low</sub>). The sentence representations are part of `reference.npz`, so states are read without the text encoder. Readouts are compared within a major class.

## Read cells against language

```python
text = model.text
high = text.state_sentence("Rod", "PHOTOTRANSDUCTION_OUTER_SEGMENT", "high")
low = text.state_sentence("Rod", "PHOTOTRANSDUCTION_OUTER_SEGMENT", "low")
t = model.encode_text([high, low])            # "This cell is a retinal rod photoreceptor cell. High photoreceptor outer-segment light-transduction machinery."
readout = adata.obsm["X_lynkeus"] @ (t[0] - t[1])
```

Sentences and cells share one space. Prompts are read most reliably in the form of the sentences of the paper: the sentence of an identity, alone or followed by a state clause (`Low …`, `Moderate …`, `High …`). `model.text.identity_sentence()` and `model.text.state_sentence()` write them for the 19 major classes and the 17 programmes with sentences.

## Edit genes in silico

```python
cells = model.tokenize(adata)

zero = model.perturb(cells, "GRM6")                                         # the input bin of GRM6 set to 0
lower = model.perturb(cells, "GRM6", bins=-2)                               # two bins down
write = model.perturb(cells, "NR2E3", write=35)                             # written in at bin 35 where a cell lacks it
occlusion = model.perturb(cells, ["GRM6", "TRPM1", "GPR179", "NYX", "LRIT3"])   # a programme: its members set to 0 together
zero.summary(by="unit")
```

| Edit | Call | Input after the edit |
| :-- | :-- | :-- |
| Zeroing | `perturb(cells, gene)` | the bin of the gene is 0; a list of genes is set to 0 together (programme occlusion) |
| Rewriting | `perturb(cells, gene, bins=k)` | the bin moves by `k` on the scale 1 … 50, for example ±2, ±4, ±6 |
| Writing in | `perturb(cells, gene, write=b)` | a gene that the input of a cell does not hold is written in at bin `b` |

Every other token of the cell stays fixed. The edited and the original input are encoded, and the displacement Δ**z** of the representation is read as

| Readout | Meaning |
| :-- | :-- |
| `displacement` | ‖Δ**z**‖₂ |
| `identity_shift` | Δ**z** along the identity direction of the unit: the unit against the other units of its major class |
| `class_shift` | Δ**z** along the direction of the major class |
| `region_shift` | Δ**z** along the regional direction of the major class (posterior segment: macula against periphery) |
| `state_shift` | Δ**z** along the state direction of the major class |
| `toward_classes` | change of the cosine similarity to each of the 19 major classes |
| `programs` | change of the 19 programme scores |

A cell is read against its major class by default; `layer="fine_type"` or `layer="subgroup"` reads it against a finer unit. The edit rules are those of the perturbation library of the paper.

## Command line and the perturbation library

```bash
lynkeus embed   eye_counts.h5ad -o eye_lynkeus.h5ad
lynkeus embed   eye_counts.h5ad -o eye_lynkeus.h5ad --vote
lynkeus perturb eye_counts.h5ad --gene GRM6 --bins 2 -o GRM6_plus2.tsv
```

The precomputed perturbation library of the whole eye (367 units, 342 million model computations) is a SQLite file. `lynkeus query` reads it; the file is named by `--db` or `$LYNKEUS_PERTURBATION_DB`.

```bash
lynkeus query zero      --major-class BC --gene GRM6          # one gene set to 0
lynkeus query dose      --gene NRL --unit-layer broad         # multi-level rewriting
lynkeus query programme --major-class RGC --top 10            # all members of a programme set to 0
lynkeus query pair      --major-class BC -o pairs.tsv         # two genes set to 0 together
```

| Table | Content |
| :-- | :-- |
| `zero` | response of a unit to one gene set to 0 |
| `shift` | responses to two bins down and two bins up |
| `write` | responses to genes written in |
| `toward` | the major class the cells shift towards after a gene is written in |
| `dose` | slopes over multi-level rewriting (±2, ±4, ±6 bins) |
| `programme` | all members of a functional programme set to 0 |
| `pair` | two genes set to 0 together, against the two single edits |

## Check the installation

```bash
python -m unittest discover -s tests     # model files, tokenizer, encoder, readouts, edits, text encoder
python examples/quickstart.py            # 285 demo cells: annotation, state readouts, edits of GRM6 and NR2E3
python examples/text_prompts.py          # the state sentences (fetches the text encoder)
```

```text
285 cells on cuda: major class matches the atlas for 98.6%, fine type for 95.4%
state readouts: 57 class-programme combinations read in these cells
                cells  displacement  identity_shift  class_shift
GRM6 zero          10       0.01086       0.0009611    0.0009611
GRM6 bins -2       10      0.003725       0.0006888    0.0006888
GRM6 bins +2        9      0.002874      -7.438e-05   -7.438e-05
5 genes zero       59      0.008511       0.0002498    0.0002498
NR2E3 write 35    274      0.004059      -5.775e-05   -5.775e-05
NR2E3 written into cones: largest gain of similarity towards Rod (+0.0030)
```

The example takes half a minute on a GPU and one to two minutes on a CPU. The demo holds 15 cells of each major class, drawn from the public data sets of the reference atlas. Runs are deterministic: a cell with more than 1,200 detected genes enters the model as a random subset of them, drawn with a seed fixed by its position in the file. On CPU and GPU, x86-64 and ARM, the representations agree to 10⁻⁶; an edit readout is a difference of two representations, so its last printed digit can differ. Tested with Python 3.10, PyTorch 2.10, NumPy 1.26 and anndata 0.11 on Linux.

The text example prints

```text
171 state sentences of the 57 licensed combinations: smallest cosine to the reference 0.9999
PHOTOTRANSDUCTION_OUTER_SEGMENT in 15 rods: readout from the sentences against the stored readout, largest difference 3.4e-03
   This cell is a retinal rod photoreceptor cell. High photoreceptor outer-segment light-transduction machinery.
```

The text representations of the reference were encoded in half precision, the example encodes in single precision.

## Model

| | |
| :-- | :-- |
| Corpus | 4,279,552 cells · 8 studies · anterior and posterior segments of the human eye |
| Reference atlas | 3,321,554 cells · 98 donors · 19 major classes · 126 fine types · 222 subgroups |
| Encoder | 12-layer Transformer · 512 dimensions · 8 heads · 31.5 M parameters |
| Text encoder | PubMedBERT (12 layers · 768 dimensions · 12 heads) with a projection to the 512 dimensions of the cell representation · 111.5 M parameters |
| Input | up to 1,200 detected genes per cell out of 24,015 · counts normalised to 10⁴ and log-transformed · 51 ordered bins (0 … 50) |
| Readouts | major class · fine type · subgroup · 19 programme scores · state readouts of 57 class–programme combinations · identity, class, regional and state shifts of an edit |
| Precision | single precision by default; `Lynkeus.from_pretrained(half=True)` runs the encoder in half precision (bfloat16) on CUDA, as for the atlas and the perturbation library |
| Files | `model.safetensors` · `config.json` · `genes.tsv` · `reference.npz` · 130 MB |
| Optional files | `text_encoder.safetensors` · `text_config.json` · `text_vocab.txt` · 446 MB — `reference_cells.npz` · 56 MB |

Gene-identity and expression-bin embeddings are summed at the input, which is what allows the bin of a single gene to be rewritten while the rest of the cell stays fixed.

## Analyses and figures of the paper

`downstream/` holds statistical analyses of the paper, the scripts of its maps, and the renderers that draw every main and supplementary figure from its source tables.

```bash
Rscript downstream/analyses/ageing/age_model_class.R RGC     # age model of one major class
python  downstream/maps/build_lineage_maps.py HC            # map of one lineage
python  downstream/build_figure.py 3                        # Fig. 3: every panel and the assembled page
python  downstream/build_figure.py S08                      # Supplementary Fig. 8
```

| Folder | Content |
| :-- | :-- |
| `analyses` | age model of every major class with pathway enrichment (dream, fgsea) · paired differential expression between macula and periphery and between the layers of the ciliary epithelium (edgeR) · glucocorticoid response of the outflow pathway (limma-voom, fgsea) |
| `maps` | maps of the lineages of Supplementary Figs. 5–12 · three-dimensional maps of Figs. 5i and 7h |
| `fig1` … `fig8`, `supp` | one renderer per group of panels and the layout of each page |
| `common` | paths, theme, palette, millimetre canvas, six-format export, page assembly |

Folders come from the environment (`LYNKEUS_DATA`, `LYNKEUS_SOURCE_DATA`, `LYNKEUS_FIGURES`); no path is written into a script. Details are in [`downstream/README.md`](downstream/README.md).

## Repository

```text
Lynkeus
├── lynkeus/            inference package: model, tokenizer, reference, readouts, edits, text encoder, command line
├── weights/            model files, fetched with `lynkeus fetch`
├── examples/           285 demo cells, quickstart.py, text_prompts.py
├── tests/              unit tests of the package
├── downstream/         analyses, maps and figures of the paper
│   ├── analyses/
│   ├── maps/
│   ├── build_figure.py
│   ├── common/
│   ├── fig1/ … fig8/
│   └── supp/
├── assets/             logo and overview figure
├── pyproject.toml
└── LICENSE
```

## Citation

*Lynkeus interprets ocular cell states and gene perturbations through natural language.*

## License

[MIT](LICENSE). Two pieces of the figure code are adapted from the R package CellChat and stay under its licence, the GNU General Public License, version 3: `downstream/supp/helpers_cellchat.R` and the function `signalingRole_heatmap_eye()` in `downstream/fig7/render_fig7.R`.
