# scanpy-pbmc3k-pipeline

A demonstration of the default Scanpy single-cell workflow on **PBMC 3k**, with **Polars** as the backend for data wrangling and **Plotnine** for visualisation. Scanpy remains the analysis engine; its native plotting functions are used only when an alternative would be awkward (cluster-aware UMAPs, dotplots, matrixplots).

## Primary entry point

The **Marimo notebook** is the canonical, reactive form of the pipeline:

- **`scripts/pbmc3k-default-pipeline.py`** — Marimo notebook (reactive Python). Edit and run via `uv run marimo edit scripts/pbmc3k-default-pipeline.py`.

Two equivalent mirrors are provided for convenience:

- **`scripts/pbmc3k-default-pipeline.qmd`** — Quarto Markdown (renders to HTML).
- **`scripts/pbmc3k-default-pipeline.ipynb`** — Jupyter notebook.

## Philosophy

- **Scanpy as the engine**: every analysis primitive (QC metrics, normalisation, HVG, PCA, neighbours, UMAP, Leiden, Wilcoxon marker test) is a scanpy call.
- **Polars for wrangling**: AnnData `obs` / `var` and marker tables flow through Polars for any aggregation, filtering, summary, or CSV write.
- **Plotnine for plots**: bespoke visualisations use the grammar of graphics.
- **Scanpy plots as the only fallback**: cluster-aware plots (UMAP, dotplot, matrixplot) use `sc.pl.*`.
- **Out of scope**: differential expression analysis and enrichment / pathway analysis (no DEA, no ORA / GSEA in this pipeline).

## Pipeline overview

1. Setup & configuration.
2. Data import (PBMC 3k via `sc.datasets.pbmc3k`).
3. EDA: QC metrics, Polars summary, Plotnine faceted distributions.
4. QC filtering (MAD-based + canonical scanpy filters, with a Plotnine threshold overlay).
5. Normalisation, HVG (scanpy default `seurat` flavour), Plotnine + scanpy HVG plots.
6. Dimensionality reduction (PCA, Plotnine PC1-vs-PC2, scanpy variance ratio).
7. Clustering (UMAP + Leiden), with both scanpy and Plotnine UMAPs.
8. Marker analysis (Wilcoxon, scanpy dotplot + matrixplot, Polars top-markers table).
9. Summary (Polars cluster composition + Plotnine bar plot, session info).

## Directory structure

```
scanpy-pbmc3k-pipeline/
├── .gitignore                 # Whitelist tracking
├── .python-version            # 3.10
├── pyproject.toml             # uv project metadata
├── uv.lock                    # Locked dependencies
├── README.md
├── AGENTS.md
├── read/                      # Raw inputs (PBMC 3k auto-downloads via scanpy)
│   └── .gitkeep
├── checkpoints/               # Intermediate AnnData (.h5ad)
│   └── .gitkeep
├── write/
│   ├── figures/               # Output plots
│   │   └── .gitkeep
│   └── tables/                # Output tables
│       └── .gitkeep
└── scripts/                   # All version-controlled code
    ├── README.md
    ├── pbmc3k-default-pipeline.qmd
    ├── pbmc3k-default-pipeline.ipynb
    └── pbmc3k-default-pipeline.py
```

## Setup

```bash
cd scanpy-pbmc3k-pipeline
uv sync
```

## Run the analysis

The Marimo notebook is the recommended entry point:

```bash
# Marimo (reactive UI) — primary
uv run marimo edit scripts/pbmc3k-default-pipeline.py

# Marimo (headless, runs every cell top-to-bottom)
uv run python scripts/pbmc3k-default-pipeline.py
```

The mirrors:

```bash
# Quarto render (HTML)
cd scripts/
quarto render pbmc3k-default-pipeline.qmd

# Jupyter
uv run jupyter lab scripts/pbmc3k-default-pipeline.ipynb
```

## Outputs

**Checkpoints**: `adata-qc.h5ad`, `adata-normalized.h5ad`, `adata-clustered.h5ad`, `adata-final.h5ad`.

**Tables** (Polars-written CSVs, prefixed by step):

- `01-qc-metrics-summary.csv`
- `05-top-markers-per-cluster.csv`
- `06-cluster-composition.csv`

**Figures** (PNGs, prefixed by step):

- `01-eda-distributions.png`, `01-qc-thresholds.png`
- `02-hvg-scanpy.png`, `02-hvg-plotnine.png`
- `03-pca-plotnine.png`, `03-pca-variance-ratio.png`
- `04-umap-clusters-scanpy.png`, `04-umap-clusters-plotnine.png`
- `05-marker-dotplot.png`, `05-marker-matrixplot.png`
- `06-cluster-composition.png`

## See also

CellTypist annotation tutorials live in the sibling project `scanpy-celltypist-tutorial/`.
