# Analyses, maps and figures of the paper

| Folder | Content |
| :-- | :-- |
| `analyses` | statistical analyses on the donor pseudobulk of the reference atlas: age model with pathway enrichment, paired differential expression between macula and periphery and between the layers of the ciliary epithelium, glucocorticoid response of the outflow pathway |
| `maps` | maps of the lineages of Supplementary Figs. 5–12 and the three-dimensional maps of Figs. 5i and 7h |
| `fig1` … `fig8` | renderers of the main figures (`render_*.R`), preparation scripts (`prep_*.R`) and the layout of each page (`page.json`) |
| `supp` | renderers of Supplementary Figs. 1–15 (`render_supp01.R` … `render_supp15.R`; `render_lineage.R` draws Supplementary Figs. 5–12, one lineage per page) and their layouts (`pages/`) |
| `common` | R and Python base: paths, reader of the pseudobulk, theme, palette, millimetre canvas, placement of names, six-format export, page assembly |
| `build_figure.py` | renders the panels of one figure and assembles its page |

## Requirements

```bash
pip install -e ".[downstream]"
```

R ≥ 4.4.

| For | R packages |
| :-- | :-- |
| the figures | `ggplot2`, `data.table`, `jsonlite`, `svglite`, `ragg`, `systemfonts`, `patchwork`, `scales`, `gtable`, `ggtext`, `ggrepel`, `ggbeeswarm`, `ggdist`, `ggridges`, `ggforce`, `ggh4x`, `ggnewscale`, `ggalluvial`, `ggsankeyfier`, `ggraph`, `igraph`, `ggdendro`, `dendextend`, `ggsignif`, `ggradar`, `ggtern`, `circlize`, `ComplexHeatmap`, `funkyheatmap`, `mascarade`, `scatterplot3d`, `plot3D`, `RColorBrewer`, `viridisLite`, `reshape2`, `MASS`, `Matrix`, `png`, `fgsea`, `CellChat`, `DBI`, `RSQLite`; `rayshader` and `rgl` for the terrains of Fig. 2h |
| the analyses | `variancePartition`, `edgeR`, `limma`, `fgsea`, `org.Hs.eg.db`, `GO.db`, `BiocParallel`, `data.table`, `jsonlite`, `ggplot2` |

Text is set in Arial, which has to be installed where R finds its fonts. The page assembler takes `Arial-Bold.ttf` for the panel letters from `LYNKEUS_FONT_DIR` if that folder is given.

## Paths

All folders come from the environment; no path is written into a script (`common/paths.py`, `common/paths.R`, `common/lynkeus_common.R`).

| Variable | Default | Content |
| :-- | :-- | :-- |
| `LYNKEUS_DATA` | `downstream/data` | the data release of the atlas: `analyses/`, `atlas/`, `evaluation/`, `perturbation_library/` |
| `LYNKEUS_SOURCE_DATA` | `downstream/source_data` | source tables of the figures: `Fig1` … `Fig8`, `SuppFig_01` … `SuppFig_15`, `maps`, `maps_fig7`, `maps_lineage`, `inputs` |
| `LYNKEUS_FIGURES` | `downstream/figures` | panels (`subpanels/`) and pages |
| `LYNKEUS_PERTURBATION_DB` | `$LYNKEUS_DATA/perturbation_library/…sqlite` | the perturbation library, read by `supp/render_lineage.R` and by `lynkeus query` |
| `RSCRIPT` | `Rscript` | the R interpreter |

## Analyses

The scripts read the donor pseudobulk of the reference atlas (`analyses/pseudobulk` of the data release: counts summed per donor, study, region and major class) and write their tables into the folder of the analysis, `$LYNKEUS_DATA/analyses/<analysis>`; tables made on the way lie in its `intermediate/`.

| Analysis | Scripts, in the order they run | Figure |
| :-- | :-- | :-- |
| `ageing` | `prepare_pseudobulk.py` → `age_model_class.R <class>` → `aggregate_classes.R` | Fig. 5, Supplementary Fig. 13 |
| `macula_periphery` | `prepare_bipolar_pairs.py` → `edger_macula_vs_periphery.R` | Fig. 6d, e |
| `ciliary_epithelium_layers` | `prepare_layer_pairs.py` → `edger_npce_vs_pce.R` | Fig. 4i |
| `outflow_glucocorticoid_response` | `voom_fgsea.R` | Fig. 4h |

```bash
python  downstream/analyses/ageing/prepare_pseudobulk.py
Rscript downstream/analyses/ageing/age_model_class.R RGC          # once per major class
Rscript downstream/analyses/ageing/aggregate_classes.R
```

| Analysis | Model |
| :-- | :-- |
| Age | `variancePartition::dream` on voom weights, ~ age + sex + region + study + (1 \| donor) in the retinal classes and ~ age + sex + study in the anterior classes, where every donor has one sample; Gene Ontology by `fgseaMultilevel` on the moderated *t* of age; Benjamini–Hochberg over all class × pathway tests, separately for the two families. Fig. 5a shows up to 12 pathways of the retinal family with *q* < 0.05, ordered by their smallest *q* and, where it is the same, by the largest \|NES\|; a pathway that overlaps a chosen one (Jaccard ≥ 0.5 or containment ≥ 0.8) is left out |
| Macula against periphery | bipolar cells of donors with both regions in one study; `edgeR` quasi-likelihood *F* test, ~ donor + region |
| Ciliary epithelium | non-pigmented against pigmented layer within donors; `edgeR` quasi-likelihood *F* test, ~ donor + layer |
| Glucocorticoid response | outflow fibroblasts read as high against low, within donor and fine type; `limma-voom`, ~ pair + level; `fgseaMultilevel` of the genes induced by dexamethasone in trabecular meshwork cells in vitro |

## Maps

The scripts read the cells of the reference atlas (`maps/atlas_cells.py`: major class, donor, study, region, fine type and subgroup of every cell) and their 512-dimensional representations from the data release, and write source tables.

```bash
python downstream/maps/build_lineage_maps.py HC      # map and state-readout ridges of one lineage; also: Rod, Cone, AC, RGC, MG, OutflowFib, CiliaryEpi
python downstream/maps/rgc_umap3d.py                 # three UMAP coordinates of the map of the ganglion cell lineage (Fig. 5i)
python downstream/maps/fig7_umap3d.py                # three UMAP coordinates of the 15 cell types of Fig. 7 (Fig. 7h)
```

A UMAP layout depends on the CPU architecture and on the number of threads, so another machine gives an equivalent map with other coordinates. The maps serve the display only: every statistic of the paper is computed on representations, not on map coordinates.

## Figures

```bash
python downstream/build_figure.py 5                  # Fig. 5
python downstream/build_figure.py 5 --panels b,c     # two panels and the page
python downstream/build_figure.py S08                # Supplementary Fig. 8
```

Each panel is drawn at its print size from its tables and exported as `pdf`, `svg`, `eps`, `ai`, `tif` and `png` with a sidecar (`.panel.json`); the page places the panels 1:1 on 180 mm. Panel sizes and positions are written only in `page.json`. Fig. 1a is artwork (`fig1/artwork`).

| Figure | Scripts |
| :-- | :-- |
| Fig. 1 | `render_fig1_bf.R` (b, f), `render_fig1_cde.R` (c, d, e) |
| Fig. 2 | `render_fig2_acdf.R` (a, c, d, f), `render_fig2_beg.R` (b, e, g), `render_fig2_h.R` (h; terrains by `terrain/render_terrain.R`) |
| Fig. 3 | `render_fig3_acgh.R`, `render_fig3_bek.R`, `render_fig3_di.R`, `render_fig3_fj.R`, `render_fig3_l.R` |
| Fig. 4 | `render_fig4_abde.R`, `render_fig4_cfg.R`, `render_fig4_hi.R` |
| Fig. 5 | `render_fig5a_ring.R` (a), `render_fig5.R` (b–g), `render_fig5_hi.R` (h, i) |
| Fig. 6 | `render_fig6.R` (a, b, d–i), `render_fig6c.R` (c); `prep_fig6d_enrichment.R` |
| Fig. 7 | `render_fig7.R` (a–g), `render_fig7_h.R` (h); `prep_fig7a_intervals.R`, `prep_fig7f_intervals.R` |
| Fig. 8 | `render_fig8_abcdef.R` (a–f), `render_fig8_ghijk.R` (g–k) |
| Supplementary Figs. 1–4, 13–15 | `supp/render_supp01.R`, `render_supp02.R`, `render_supp03.R`, `render_supp03_fgh.R`, `render_supp04.R`, `render_supp13.R`, `render_supp14.R`, `render_supp15.R` |
| Supplementary Figs. 5–12 | `supp/render_lineage.R` |

The three preparation scripts compute donor bootstrap intervals and one enrichment from result tables of the data release and write them to the source tables; they run before the renderers of their figure:

```bash
Rscript downstream/fig6/prep_fig6d_enrichment.R
Rscript downstream/fig7/prep_fig7a_intervals.R
Rscript downstream/fig7/prep_fig7f_intervals.R
```

For most panels the renderer also writes the values it draws to the source tables of its figure, so that there is a table of exactly what is on the page.

## Notes

- Names of the functional programmes are those of Supplementary Table 1 of the paper and of `weights/reference.npz`. Tables of the data release write the two programmes that are read by the regression head alone with a prefix, which `programme_id()` of `common/lynkeus_common.R` takes off.
- The age analysis names its two model families `retinal_prespecified` and `anterior_extended`, as the Supplementary Tables do.
- `supp/helpers_cellchat.R` and the function `signalingRole_heatmap_eye()` of `fig7/render_fig7.R` are adapted from CellChat 2.2.0.9001 and stay under its licence, the GNU General Public License, version 3.
- Drawing is deterministic: every seed is fixed in the scripts. Page files of one figure are best made on one machine: the same vector panel can differ in single pixels of its preview between CPU architectures.
