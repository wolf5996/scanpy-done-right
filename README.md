# scanpy-pbmc3k-pipeline

**A modern, opinionated re-implementation of the canonical Scanpy PBMC 3k tutorial.**

This repository answers a simple question: *what does the standard single-cell RNA-seq workflow look like when you stop using pandas, seaborn, conda, and Jupyter — and start using the tools that are actually pleasant to work with in 2026?*

Here, the classic PBMC 3k pipeline is rebuilt from scratch with a deliberately modern stack:

| Role | The old way | The way this repo does it |
|------|-------------|---------------------------|
| **Analysis engine** | Scanpy | **Scanpy** (unchanged — still the best in class) |
| **Data wrangling** | pandas | **Polars** (eager, fast, composable) |
| **Visualisation** | seaborn / matplotlib | **Plotnine** (grammar-of-graphics, i.e. ggplot for Python) |
| **Environment & packages** | conda / pip | **uv** (unified, reproducible, and actually fast) |
| **Notebook environment** | Jupyter | **Marimo** (reactive, reproducible, version-control-friendly) |

Scanpy's native plotting functions (`sc.pl.umap`, `sc.pl.dotplot`, etc.) are kept as the **only** fallback — used when an alternative would be genuinely awkward, not because there is no better way.

Quarto `.qmd` and Jupyter `.ipynb` mirrors are included for comparison, but the Marimo notebook is the canonical form.

---

## Why this exists

Most Scanpy tutorials are trapped in a 2019 toolchain: pandas for wrangling, seaborn for plots, conda for environments, and Jupyter notebooks that silently depend on execution order. This repo demonstrates that you do not need to accept that. The workflow is the same — QC, normalisation, HVG, PCA, UMAP, Leiden clustering, marker genes — but the developer experience is materially better.

**Who this is for:**

- **Bioinformaticians** who already know Scanpy and are tired of pandas performance cliffs, matplotlib boilerplate, and conda environment drift.
- **General data scientists** who want to see what a "modern Python" single-cell workflow looks like, whether or not they have touched scRNA-seq before.

---

## Tech stack in detail

- **Scanpy** — the analysis engine. Every primitive (`sc.pp.*`, `sc.tl.*`, `sc.get.*`) is a scanpy call.
- **Polars** — the wrangling backend. `adata.obs`, `adata.var`, and marker tables are converted with `pl.from_pandas(...)` for aggregation, filtering, summary, and CSV export.
- **Plotnine** — the default plotting library. Bespoke visualisations (distributions, threshold overlays, HVG plots, PCA, UMAP, bar plots) use the grammar of graphics.
- **Matplotlib** — retained only for capturing `sc.pl.*` figures (`savefig`, `close`).
- **uv** — environment and dependency manager. One `uv sync` and you are ready.
- **Marimo** — the primary notebook environment. Reactive, Python-first, and git-friendly.
- **Quarto & Jupyter** — provided as format comparisons. See how the same pipeline looks in `.qmd` (pandoc / knitr-style) and `.ipynb` (classic cell-based).

**Out of scope by design:** differential expression analysis and enrichment / pathway analysis (no DEA, no ORA / GSEA here).

---

## Primary entry point

The **Marimo notebook** is the canonical, reactive form of the pipeline:

- **`scripts/pbmc3k-default-pipeline.py`** — Marimo notebook. Edit and run via `uv run marimo edit scripts/pbmc3k-default-pipeline.py`.

Format mirrors (included for comparison):

- **`scripts/pbmc3k-default-pipeline.qmd`** — Quarto Markdown (renders to HTML).
- **`scripts/pbmc3k-default-pipeline.ipynb`** — Jupyter notebook.

---

## Pipeline overview

1. **Setup** & configuration (`uv`, imports).
2. **Data import** — PBMC 3k via `sc.datasets.pbmc3k`.
3. **EDA** — QC metrics, Polars summary, Plotnine faceted distributions.
4. **QC filtering** — MAD-based + canonical scanpy filters, with a Plotnine threshold overlay.
5. **Normalisation & HVG** — scanpy default `seurat` flavour, Plotnine + scanpy HVG plots.
6. **Dimensionality reduction** — PCA, Plotnine PC1-vs-PC2, scanpy variance ratio.
7. **Clustering** — UMAP + Leiden, with both scanpy and Plotnine UMAPs.
8. **Marker analysis** — Wilcoxon, scanpy dotplot + matrixplot, Polars top-markers table.
9. **Summary** — Polars cluster composition + Plotnine bar plot, session info.

---

## Directory structure

```
scanpy-pbmc3k-pipeline/
├── .gitignore                 # Whitelist tracking
├── .python-version            # 3.10
├── pyproject.toml             # uv project metadata
├── uv.lock                    # Locked dependencies
├── README.md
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

---

## Setup

```bash
cd scanpy-pbmc3k-pipeline
uv sync
```

---

## Run the analysis

The Marimo notebook is the recommended entry point:

```bash
# Marimo (reactive UI) — primary
uv run marimo edit scripts/pbmc3k-default-pipeline.py

# Marimo (headless, runs every cell top-to-bottom)
uv run python scripts/pbmc3k-default-pipeline.py
```

The format mirrors (for comparison):

```bash
# Quarto render (HTML)
cd scripts/
quarto render pbmc3k-default-pipeline.qmd

# Jupyter
uv run jupyter lab scripts/pbmc3k-default-pipeline.ipynb
```

---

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

---

## See also

CellTypist annotation tutorials live in the sibling project `scanpy-celltypist-tutorial/`.
