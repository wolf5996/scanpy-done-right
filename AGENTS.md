# AGENTS.md: scanpy-pbmc3k-pipeline

Project conventions for the modern Scanpy PBMC 3k analysis pipeline. The same conventions apply across all three notebook formats (Quarto `.qmd`, Jupyter `.ipynb`, Marimo `.py`).

## Project Overview

End-to-end PBMC 3k workflow: data import, QC, normalisation, clustering, and marker analysis. CellTypist annotation is **not** part of this project; see the sibling `scanpy-celltypist-tutorial/`. Differential expression analysis and enrichment / pathway analysis (ORA, GSEA) are **out of scope** by design.

## Stack philosophy

- **Scanpy is the analysis engine**: every analysis primitive (`sc.pp.*`, `sc.tl.*`, `sc.get.*`) is a scanpy call.
- **Polars is the wrangling backend**: convert `adata.obs` / `adata.var` / marker tables with `pl.from_pandas(...)`, then aggregate, filter, summarise, and write CSVs in Polars.
- **Plotnine is the default plotting library**: bespoke plots (histograms, scatters, threshold overlays, HVG mean-vs-dispersion, custom UMAP / PCA) use `ggplot(...) + geom_*()`.
- **Scanpy plots are the only fallback**: cluster-aware plots that need access to AnnData internals (`sc.pl.umap`, `sc.pl.dotplot`, `sc.pl.matrixplot`, `sc.pl.highly_variable_genes`, `sc.pl.pca_variance_ratio`).
- **No seaborn, no R, no enrichment**: keep the surface area focused on Polars + Plotnine + Scanpy.

## The read / write / checkpoints triad

- **`read/`**: Raw input data and reference files. PBMC 3k auto-downloads through `sc.datasets.pbmc3k`; the directory exists for any future raw inputs. Code reads from here but never writes to it.
- **`checkpoints/`**: Serialised AnnData objects (`.h5ad`) that pass state between pipeline steps.
- **`write/`**: All human-facing outputs. Split into `write/figures/` (PNGs from Plotnine + scanpy) and `write/tables/` (CSVs written via Polars `write_csv`).

## Naming conventions

### File naming: hyphens

All filenames use **hyphens** (`-`): `pbmc3k-default-pipeline.qmd`, `01-eda-distributions.png`.

### Code naming: snake_case

All Python variable and function names use **snake_case** (`_`): `adata_qc`, `n_genes_by_counts`, `plot_umap`, `top_markers_pl`.

### Output prefixes

Every output file is prefixed with its step number:

- **`01-`** EDA + QC thresholds.
- **`02-`** Normalisation + HVG.
- **`03-`** Dimensionality reduction.
- **`04-`** Clustering + UMAP.
- **`05-`** Marker analysis.
- **`06-`** Summary.

### Variable descriptiveness

Variable names must make their stage and type obvious:

| Bad | Good | Why |
|---|---|---|
| `adata` | `adata_qc`, `adata_norm`, `adata_clu`, `adata_mark` | What stage of processing? |
| `df` | `obs_pl`, `var_pl`, `top_markers_pl` | Polars DataFrame of what? |
| `p` | `plot_pca`, `plot_umap`, `plot_eda` | What does the plot show? |

## Path conventions

- All paths are **relative** from `scripts/`: `../read/`, `../checkpoints/`, `../write/figures/`, `../write/tables/`.
- Paths appear **inline at point of use**: never defined as upfront variables.

## Self-contained code chunks

Every code chunk is independently runnable. Pattern:

```python
# Libraries ----------
import scanpy as sc
import polars as pl

# Inputs ----------
adata = sc.read_h5ad('../checkpoints/adata-qc.h5ad')

# Processing ----------
sc.pp.normalize_total(adata, target_sum=1e4)

# Outputs ----------
adata.write('../checkpoints/adata-normalized.h5ad')
```

## Wrangling pattern: Polars over pandas

Whenever you need to look at a column, summarise, filter, or write a CSV:

```python
obs_pl = pl.from_pandas(adata.obs)
qc_summary = obs_pl.select(['n_genes_by_counts', 'total_counts', 'pct_counts_mt']).describe()
qc_summary.write_csv('../write/tables/01-qc-metrics-summary.csv')
```

Pandas only appears as a transient: `pl.from_pandas(...)` to enter Polars, `.to_pandas()` to hand a frame to Plotnine (which expects pandas).

## Plot pattern: Plotnine first, scanpy fallback

```python
# Plotnine: bespoke
plot_pca = (
    ggplot(pca_df.to_pandas(), aes(x='PC1', y='PC2', color='n_genes'))
    + geom_point(alpha=0.5, size=0.5)
    + theme_minimal()
)
plot_pca.save('../write/figures/03-pca-plotnine.png', dpi=150)

# Scanpy: cluster-aware fallback
sc.pl.umap(adata, color=['leiden'], legend_loc='on data', show=False)
plt.savefig('../write/figures/04-umap-clusters-scanpy.png', dpi=150, bbox_inches='tight')
plt.close()
```

## Prose format

Section descriptions use **bullet points with bold key terms**, never paragraphs. Markdown lists must have a blank line before the first bullet (pandoc requirement). Avoid em dashes; use bold labels with colons in bullets instead.

## Dependencies (managed via uv)

- **scanpy**: single-cell analysis toolkit.
- **polars**: data wrangling backend.
- **plotnine**: grammar of graphics for Python.
- **matplotlib**: required for `sc.pl.*` figure capture.
- **leidenalg**: graph clustering backend for `sc.tl.leiden`.
- **jupyter**, **ipykernel**, **nbformat**: Jupyter notebook support and conversion.
- **marimo**: reactive Python notebooks.
- **pyarrow**: backend for Polars / IPC.

## Setup

```bash
uv sync
```

## Running the analysis

```bash
cd scripts/
quarto render pbmc3k-default-pipeline.qmd     # Quarto -> HTML
uv run jupyter lab pbmc3k-default-pipeline.ipynb
uv run marimo edit pbmc3k-default-pipeline.py # reactive UI
uv run python pbmc3k-default-pipeline.py      # headless top-to-bottom run
```

## Tracked files

Only `scripts/` plus the top-level whitelist files (`README.md`, `AGENTS.md`, `pyproject.toml`, `uv.lock`, `.python-version`, `.gitkeep` placeholders) are version-controlled. See `.gitignore` for the exact whitelist.
