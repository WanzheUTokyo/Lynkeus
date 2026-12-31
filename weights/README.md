# Model files

`lynkeus fetch` downloads the files into this folder and checks the SHA-256 of each. The same files can be placed here by hand.

| File | Size | Content |
| :-- | --: | :-- |
| `model.safetensors` | 126 MB | expression encoder and programme regression head |
| `config.json` | 1 KB | dimensions of the encoder, number of bins, gene budget, seed of the gene subset |
| `genes.tsv` | 0.4 MB | the 24,015 genes the model reads, with their tokens |
| `reference.npz` | 3.8 MB | the 367 units of the atlas (19 major classes, 126 fine types, 222 subgroups): centroids, readout directions, representations of the state sentences, licensed class–programme combinations |
| `text_encoder.safetensors`, `text_config.json`, `text_vocab.txt` | 446 MB | text encoder and its vocabulary; `lynkeus fetch --text` |
| `reference_cells.npz` | 56 MB | representations and labels of 54,527 reference cells for the neighbour vote; `lynkeus fetch --cells` |

## Where the files come from

By default `lynkeus fetch` downloads from the `v1.0.0` release of <https://github.com/WanzheUTokyo/Lynkeus/releases> (`https://github.com/WanzheUTokyo/Lynkeus/releases/download/v1.0.0/{name}`). Another mirror can be given at run time:

```bash
export LYNKEUS_WEIGHTS_URL="https://<host>/<path>/{name}"     # optional mirror, {name} is replaced by the file name
lynkeus fetch --text --cells
```

`LYNKEUS_WEIGHTS` names another folder for the files; without it the package looks in `weights/` of a clone of the repository and then in the user cache. Release notes and mirrors are also listed at <https://lynkeusatlas.com/resources.html>.

## Checksums

```text
e4ff86a2a32dc33f56355f0e4608b59ebc3197e9a5e06ec4e8b045da07d9fe26  model.safetensors
19e75fbf72c75c776326c0d84e9b155a323e97abe09d4c279e8cd73510af5377  config.json
74ff7066960ccdc3337d5a700761db91ddb75c32ef58cb723e426a9936e29876  genes.tsv
d8d90e4f9746a156a1c4dd71f9966ec9c00e82a5ce0d06b5f0e0c5afc9717403  reference.npz
a153677f1ec5c67f6f054f9a4608b60ca8ba6ac518ad535ea7306a01c0df8794  text_encoder.safetensors
39adcebdef42b32bb802ec1ec009720eb91a1e65d577a2c9da3d5044b166bd21  text_config.json
79489a52be45e6fa033521e8ce8e4f62aedc0a742ee2aa6fc04667e5b0b1454d  text_vocab.txt
36aab639c5e9e562a97b81d4e3032c998e8dc3c0a9ab41f7ee420455ae69f0f9  reference_cells.npz
```

## Notes

- Tokens are numbered 0 … 24,014 in `genes.tsv`, followed by `<pad>` and `<cls>`. Genes marked `priority` are always kept when a cell has more detected genes than the budget of 1,200.
- The names of the functional programmes are those of Supplementary Table 1 of the paper.
- The stored representations of the atlas were computed in half precision (bfloat16). For a cell within the gene budget the package returns the stored representation to a cosine above 0.999 in single precision. A cell with more than 1,200 detected genes enters as a random subset of them; the atlas drew that subset with the row of the cell in its corpus as seed, so the same cell in another file gets another subset and a close but not identical representation (mean cosine 0.99 in the demo cells).
