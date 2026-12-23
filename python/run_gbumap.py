"""
Glass Box UMAP, step 2 of 3: fit the model and compute exact per-gene
contributions to each cell's embedding coordinates.

Run from the repository root, in the `glassumap` conda environment
(see environment_glassbox.yml):

    conda activate glassumap
    python python/run_gbumap.py            # default folder: results/glassbox

Reads  <dir>/expr_hvg.npy             (cells x genes, written by script 06)
Writes <dir>/gbumap_embedding.npy     (cells, 2)
       <dir>/gbumap_contributions.npy (cells, 2, genes)

Uses glass-box-umap 0.1.0 (Arcadia Science). On Apple Silicon, PyTorch
uses the MPS backend (~11 s per epoch for ~47,000 cells x 500 genes).
"""

import argparse
from pathlib import Path

import numpy as np
from glass_box_umap import GlassBoxUMAP


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--dir", default="results/glassbox",
                        help="folder holding expr_hvg.npy; outputs are written here too")
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    d = Path(args.dir)
    expr = np.load(d / "expr_hvg.npy")
    print("Matrix shape:", expr.shape)

    model = GlassBoxUMAP(
        n_components=2,
        n_neighbors=15,
        min_dist=0.1,
        pca_components=50,
        epochs=args.epochs,
        batch_size=5000,
        random_state=args.seed,
        quiet=False,
    )

    embedding = model.fit_transform(expr)
    np.save(d / "gbumap_embedding.npy", embedding)          # (cells, 2)

    contributions = model.compute_contributions(expr)
    np.save(d / "gbumap_contributions.npy", contributions)  # (cells, 2, genes)

    print("Embedding:", embedding.shape, "| contributions:", contributions.shape)
    print("Done. Next: Rscript scripts/07_glassbox_import_and_plot.R")


if __name__ == "__main__":
    main()
