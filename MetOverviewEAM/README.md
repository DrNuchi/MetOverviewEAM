# Metformin in experimental autoimmune myocarditis — snRNA-seq and metabolomics analysis code

Analysis code for:

> Stefańska M, Ejiohuo O, Kot M, Kucukbalaban B, Blatkiewicz M, Plewka P, Stępniak-Konieczna E, Szyszka M, Sarad K, Ruciński M, Zeyland J. **Metformin reduces cardiac fibrosis and is associated with remodelled intercellular signalling in experimental autoimmune myocarditis.** *Experimental Cell Research* (2026) 115279. https://doi.org/10.1016/j.yexcr.2026.115279

The scripts cover three parts of the study:

- **Single-nucleus RNA-seq** (scripts 01–04): cell–cell communication (CellChat), pseudo-bulk differential expression (DESeq2) and pathway enrichment (GO, KEGG, MSigDB Hallmark GSEA).
- **Glass Box UMAP** (scripts 06–07 + `python/run_gbumap.py`): an interpretable UMAP of the same nuclei with exact per-gene contributions to each cell's position, summarised per cell type and condition.
- **Untargeted metabolomics** (script 05, Metabolon): cardiac energetics (ATP/ADP against TCA-cycle, NAD and glutathione readouts).

All analyses compare three groups of male BALB/c mice:

| Label | Group |
|---|---|
| `Day0_Control` | healthy baseline |
| `Day40_Control` | untreated EAM, day 40 |
| `Day40_Metformin` | EAM + metformin (250 mg/kg, oral gavage every other day from day 17), day 40 |

## Repository layout

```
.
├── config.R                          # paths, metadata column names, group labels, thresholds
├── install_packages.R                # one-off dependency installation
├── run_all.R                         # runs the R scripts (Glass Box UMAP is run separately)
├── environment_glassbox.yml          # conda environment for the Glass Box UMAP Python step
├── docs/
│   └── glassbox_umap.md              # Glass Box UMAP setup, API notes and caveats
├── python/
│   └── run_gbumap.py                 # fits Glass Box UMAP, computes gene contributions
├── R/
│   ├── compat.R                      # is.R() shim for archived CellChat on R >= 4.4
│   └── metabolomics_utils.R          # Metabolon heart-data loader and helpers
└── scripts/
    ├── 01_cellchat_differential.R    # balanced CellChat per group, merged comparison, rankNet stats
    ├── 02_pseudobulk_DEG_pathways.R  # per-mouse pseudo-bulk DESeq2, GO/KEGG ORA, Hallmark GSEA
    ├── 03_cellchat_SELL_followup.R   # disease-specific pathways, SELL signalling, Sell expression
    ├── 04_umap_and_cmap_plot.R       # UMAP by group; LINCS L1000 connectivity bar chart
    ├── 05_metabolomics_heart_energetics.R    # heart: ATP/ADP vs TCA, NAD and glutathione arms
    ├── 06_glassbox_export_matrix.R   # Glass Box UMAP 1/3: export HVG matrix to .npy
    └── 07_glassbox_import_and_plot.R # Glass Box UMAP 3/3: embedding, plots, contributions
```

## Data

Raw and processed snRNA-seq data are deposited in GEO under accession **[GSE333296](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE333296)**.

The scripts start from the annotated Seurat object (`ifnb_annotatated01122025.RDs`), which must contain these metadata columns:

| Column | Content |
|---|---|
| `Subgroup` | group label (`Day0_Control`, `Day40_Control`, `Day40_Metformin`) |
| `Sample` | mouse ID (one pseudo-bulk replicate per mouse) |
| `celltype` | cell-type annotation (taken from `Idents()` if absent) |

Place the object at `data/ifnb_annotatated01122025.RDs`, or point to it:

```r
Sys.setenv(EAM_SEURAT_RDS = "/path/to/ifnb_annotatated01122025.RDs")
```

Column names and labels can be changed in `config.R`.

### Metabolomics

Metabolomics data (Metabolon global discovery panel; heart, n = 6 per group) are deposited in MetaboLights (accession to be added). Script 05 reads the Metabolon export files from `data/metabolomics/`, or from the folder set with `Sys.setenv(EAM_METABOLOMICS_DIR = "/path/to/metabolome")`:

| Files |
|---|
| `metadataH.csv`, `logtransformedH.csv`, `chemicalannotationH.csv` |

`logtransformedH.csv` holds natural-log values with samples in rows (`PARENT_SAMPLE_NAME`, `GROUP_NAME`, then one column per `CHEM_ID`). `GROUP_NAME` values `day 0`, `day 40` and `day 40 metformin` are mapped to Healthy, EAM and Metformin in `config.R`.

## Running

```r
source("install_packages.R")   # once
```

```bash
Rscript run_all.R              # from the repository root
```

Glass Box UMAP needs a Python step between its two R scripts, so it is run on its own (setup in [`docs/glassbox_umap.md`](docs/glassbox_umap.md)):

```bash
Rscript scripts/06_glassbox_export_matrix.R
conda activate glassumap            # conda env create -f environment_glassbox.yml
python python/run_gbumap.py
Rscript scripts/07_glassbox_import_and_plot.R
```

Each script can also be run on its own from the repository root (script 03 reads the CellChat objects saved by script 01). To run only one part, set `RUN_SNRNA` or `RUN_METAB` to `FALSE` at the top of `run_all.R`. All outputs go to `results/`:

| Folder | Contents |
|---|---|
| `results/cellchat/` | QC cell counts before/after balancing, interaction comparisons, differential networks and heatmaps, rankNet statistics, signalling-role heatmaps, pathway-strength matrix, SELL follow-up, saved CellChat objects |
| `results/pseudobulk/` | pseudo-bulk count matrices per cell type |
| `results/DEG/` | DESeq2 results per cell type × contrast, and a summary table |
| `results/pathway/` | GO-BP, KEGG and Hallmark GSEA tables |
| `results/plots/` | volcano plots, enrichment dot plots, GSEA curves, cross-cell-type bubble plots, UMAP, CMap bar chart |
| `results/metabolomics/` | heart ATP/ADP and negative-arm tables, summary table and figure; list of annotated heart metabolite names by pathway |
| `results/glassbox/` | Glass Box UMAP plots (cell types, split by condition), top-10 contributing genes per cell type, contribution heatmap, mean contributions per cell type × condition, cosine distances between condition profiles; plus the `.npy` hand-off files |
| `results/sessionInfo.txt` | R and package versions of the run |

## Methods notes

- **Balanced CellChat.** Before inference, each cell type is down-sampled to the same number of nuclei in every group (the minimum across groups; types with < 10 nuclei in any group are dropped), so that differences in inferred communication are not driven by cell numbers. CellChatDB.mouse, `computeCommunProb(type = "triMean", population.size = TRUE)`, `filterCommunication(min.cells = 10)`. Seed 42.
- **Inferred, not measured.** CellChat interactions are computational predictions from ligand–receptor expression, not measured signalling.
- **Pseudo-bulk DESeq2.** Raw counts summed per mouse × cell type; genes kept with ≥ 1 count in ≥ 2 samples; significance at FDR < 0.05 and |log2FC| > 1. Contrasts: Day40_Control vs Day0_Control, Day40_Metformin vs Day40_Control, Day40_Metformin vs Day0_Control.
- **Pathways.** GO-BP and KEGG over-representation (clusterProfiler, tested genes as background, BH correction); fgsea on MSigDB Hallmark sets with genes ranked by the DESeq2 Wald statistic.
- **Glass Box UMAP.** The 500 most variable genes (log-normalised) are embedded with Glass Box UMAP (Arcadia Science, v0.1.0; 15 neighbours, min_dist 0.1, 50 PCA components, 100 epochs, seed 42). Each cell's coordinates decompose exactly into per-gene contributions; mean absolute contributions per cell type show which genes drive its position, which is not the same as differential expression. Cosine distances between condition-level contribution profiles within a cell type are descriptive, with no replicate-level statistics.
- **Cardiac energetics (heart metabolomics).** For the metformin vs EAM contrast, the ATP/ADP ratio (formed on linear values) is the primary readout, alongside ATP, ADP and AMP. It is set against three comparison arms: TCA-cycle intermediates, the NAD pool, and glutathione (GSH, GSSG, GSH/GSSG). Individual metabolites are tested on the natural-log scale with Welch t-tests (nominal p), and effect sizes are reported as log2 fold changes. These are metabolite-level readouts, not measurements of ATP turnover or respiration.
- **CMap.** The LINCS L1000 connectivity score in script 04 comes from an external query and is entered by hand for plotting.

## Software

R ≥ 4.3 with tidyverse, Seurat (v5), CellChat (v2), DESeq2, clusterProfiler, org.Mm.eg.db, enrichplot, msigdbr, fgsea, ComplexHeatmap, pheatmap, Polychrome, reticulate and tidyverse packages; Python 3.10 with glass-box-umap 0.1.0 for the Glass Box UMAP step. CellChat network plots were produced with igraph 1.6.0 (see `install_packages.R`). Exact versions of a run are written to `results/sessionInfo.txt`.

## Citation

Please cite the article above if you use this code (see `CITATION.cff`). For the Glass Box UMAP method, also cite Arcadia Science, *From black box to glass box: Making UMAP interpretable with exact feature contributions* (https://thestacks.org/publications/method-glass-box-umap).

## License

Code released under the MIT License (see `LICENSE`).

## Contact

Authors — for questions about the code, please open an issue.
