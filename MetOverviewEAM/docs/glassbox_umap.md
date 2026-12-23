# Glass Box UMAP: setup and notes

Interpretable UMAP embedding of the snRNA-seq data with exact per-gene feature contributions, using [Glass Box UMAP](https://github.com/Arcadia-Science/glass-box-umap) (Arcadia Science, v0.1.0). R (Seurat) prepares the data and makes the plots; Python fits the model.

## Workflow

```
scripts/06_glassbox_export_matrix.R   ->  results/glassbox/expr_hvg.npy
python/run_gbumap.py                  ->  gbumap_embedding.npy + gbumap_contributions.npy
scripts/07_glassbox_import_and_plot.R ->  plots, contribution tables, condition distances
```

Run all three from the repository root:

```bash
Rscript scripts/06_glassbox_export_matrix.R
conda activate glassumap
python python/run_gbumap.py
Rscript scripts/07_glassbox_import_and_plot.R
```

## Why Python runs outside R

Fitting the PyTorch model through `reticulate` on 47,416 cells repeatedly terminated the R session on a 16 GB Mac, so data pass between R and Python as `.npy` files. Training ran on the Apple GPU (PyTorch MPS backend) at about 11 s per epoch for 100 epochs.

## Tested environment

| Component | Version / detail |
|---|---|
| OS | macOS, Apple Silicon (arm64), 16 GB RAM |
| Python | 3.10 (conda env `glassumap`) |
| glass-box-umap | 0.1.0 (installed from GitHub) |
| R | Seurat v5, reticulate, dplyr, tibble, ggplot2, pheatmap, Polychrome |

## Python environment

```bash
conda env create -f environment_glassbox.yml
conda activate glassumap
```

or by hand:

```bash
conda create -n glassumap python=3.10
conda activate glassumap
pip install git+https://github.com/Arcadia-Science/glass-box-umap.git
```

If `conda: command not found` appears after installing Miniconda, run `source ~/.zshrc` or open a new terminal.

## API notes

| Wrong / assumed | Correct |
|---|---|
| `use_pca=True`, `n_pca_components=50` | `pca_components=50` |
| `encoder_dims=...` | not a parameter (use `encoder_kwargs` if customising) |
| `model.get_contributions()` | `model.compute_contributions()` |
| contributions shape `(cells, genes, 2)` | `(cells, 2, genes)`, so index with `contributions[, d, ]` in R |

Inspect the constructor with `python -c "import glass_box_umap as g; help(g.GlassBoxUMAP.__init__)"`.

In R, `use_condaenv("glassumap", required = TRUE)` is not needed for any step. If you do use it, it must run before any package starts Python (restart R first).

## Reproducibility notes and caveats

- `random_state = 42` in Python; R steps use `set.seed(42)`.
- Results depend on the HVG set (`GB_NFEATURES = 500` in `config.R`). Changing it changes the embedding and contributions, so re-export and re-fit.
- Contributions are exact for the fitted network, but the network is itself a trained model of the HVG matrix. Read them as drivers of the embedding, not as differential expression.
- Cosine distances between condition profiles are descriptive, with no replicate-level statistics. Word any "rescue" conclusions accordingly.
- Cell types absent from a condition are skipped in the distance analysis.
- The `.npy` files are large and are not committed (`.gitignore`).

## Citation

Arcadia Science. From black box to glass box: Making UMAP interpretable with exact feature contributions. https://thestacks.org/publications/method-glass-box-umap
