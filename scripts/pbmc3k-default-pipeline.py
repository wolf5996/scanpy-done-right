# Marimo mirror of pbmc3k-default-pipeline.qmd
# Modern Scanpy pipeline on PBMC 3k powered by Polars (wrangling) + Plotnine (viz),
# with Scanpy's own plotting functions as the only fallback.

import marimo

__generated_with = "0.23.5"
app = marimo.App(width="medium", app_title="PBMC 3k Default Pipeline")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # PBMC 3k Default Scanpy Pipeline

    - **Scanpy as the engine**: every analysis step uses scanpy primitives.
    - **Polars for wrangling**: AnnData `obs` / `var` and marker tables flow through Polars.
    - **Plotnine for plots**: bespoke visualisations use the grammar of graphics.
    - **Scanpy plots as the only fallback**: cluster-aware plots (UMAP, dotplot, matrixplot) use scanpy's native functions.
    - **Out of scope**: enrichment / pathway analysis (no ORA / GSEA).
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Setup and Configuration

    - **Purpose**: Configure analysis environment and import required libraries.
    - **Scanpy settings**: Set verbosity and figure parameters for consistent output.
    - **Reproducibility**: Set random seeds for deterministic results.
    """)
    return


@app.cell
def _():
    import os

    import matplotlib.pyplot as plt
    import numpy as np
    import polars as pl
    import scanpy as sc
    from plotnine import (
        aes,
        element_text,
        facet_wrap,
        geom_histogram,
        geom_point,
        geom_vline,
        ggplot,
        labs,
        scale_color_gradient,
        theme,
        theme_minimal,
        geom_bar
    )

    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    os.makedirs("../checkpoints", exist_ok=True)
    os.makedirs("../write/figures", exist_ok=True)
    os.makedirs("../write/tables", exist_ok=True)

    sc.settings.verbosity = 3
    sc.settings.set_figure_params(dpi=80, facecolor="white")

    np.random.seed(42)
    plt.rcParams["figure.figsize"] = (10, 8)
    return (
        aes,
        element_text,
        facet_wrap,
        geom_bar,
        geom_histogram,
        geom_point,
        geom_vline,
        ggplot,
        labs,
        np,
        pl,
        plt,
        sc,
        scale_color_gradient,
        theme,
        theme_minimal,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Data Import

    - **Dataset**: PBMC 3k from 10x Genomics (provided by scanpy).
    - **Polars inspection**: Convert AnnData `obs` / `var` to Polars DataFrames for quick exploration.
    - **Initial check**: Verify dimensions and data structure.
    """)
    return


@app.cell
def _(sc):
    adata_raw = sc.datasets.pbmc3k()

    print(f"Observations (cells): {adata_raw.n_obs}")
    print(f"Variables (genes): {adata_raw.n_vars}")
    return (adata_raw,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Exploratory Data Analysis (EDA)

    - **QC metrics**: Mitochondrial genes flagged, then `sc.pp.calculate_qc_metrics`.
    - **Polars summary**: `describe()` over the QC columns.
    - **Plotnine distributions**: faceted histogram across `n_genes_by_counts`, `total_counts`, `pct_counts_mt`.
    - **Save tidy summary**: QC summary written as a CSV via Polars.
    """)
    return


@app.cell
def _(
    adata_raw,
    aes,
    element_text,
    facet_wrap,
    geom_histogram,
    ggplot,
    labs,
    pl,
    sc,
    theme,
    theme_minimal,
):
    # creating a copy
    adata_eda = adata_raw.copy()

    # calculation of mt percentage
    adata_eda.var["mt"] = adata_eda.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata_eda, qc_vars=["mt"], inplace=True)

    # summary statistics with polars
    obs_eda_pl = pl.from_pandas(adata_eda.obs)
    qc_summary = obs_eda_pl.select(["n_genes_by_counts", "total_counts", "pct_counts_mt"]).describe()

    print("--- QC Metrics Summary ---")
    print(qc_summary)
    qc_summary.write_csv("../write/tables/01-qc-metrics-summary.csv")

    # visualisation of qc metrics with plotnine
    qc_long = (
        obs_eda_pl
        .select(["n_genes_by_counts", "total_counts", "pct_counts_mt"])
        .unpivot(variable_name="metric", value_name="value")
    )

    plot_eda = (
        ggplot(qc_long.to_pandas(), aes(x="value"))
        + geom_histogram(bins=50, fill="steelblue", color="black")
        + facet_wrap("~ metric", scales="free", ncol=3)
        + theme_minimal()
        + theme(figure_size=(15, 4), strip_text=element_text(weight="bold"))
        + labs(title="QC metric distributions (raw)", x="", y="Cell count")
    )
    plot_eda.show()
    plot_eda.save("../write/figures/01-eda-distributions.png", dpi=150)
    return (adata_eda,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Quality Control and Filtering

    - **MAD-based thresholds**: Polars one-liner for robust outlier boundaries on `n_genes_by_counts`.
    - **Filtering criteria**:

      - Cells: min 200 genes, max 2500 genes, less than 5% mitochondrial.
      - Genes: detected in at least 3 cells.

    - **Plotnine cut-off plot**: histogram of `n_genes_by_counts` with vertical lines at the chosen thresholds.
    - **Checkpoint**: Save filtered AnnData.
    """)
    return


@app.cell
def _(
    adata_eda,
    aes,
    geom_histogram,
    geom_vline,
    ggplot,
    labs,
    pl,
    sc,
    theme,
    theme_minimal,
):
    # calculation of qc thresholds
    obs_qc_pl = pl.from_pandas(adata_eda.obs)
    n_genes_median = obs_qc_pl["n_genes_by_counts"].median()
    n_genes_mad = (obs_qc_pl["n_genes_by_counts"] - n_genes_median).abs().median()
    n_genes_lower = n_genes_median - 3 * n_genes_mad
    n_genes_upper = n_genes_median + 3 * n_genes_mad

    print(f"MAD-based n_genes thresholds: {n_genes_lower:.0f} - {n_genes_upper:.0f}")
    print("Using fixed thresholds: 200 - 2500 genes")

    # visualisation of thresholds
    plot_thresholds = (
        ggplot(obs_qc_pl.to_pandas(), aes(x="n_genes_by_counts"))
        + geom_histogram(bins=50, fill="steelblue", color="black")
        + geom_vline(xintercept=[200, 2500], linetype="dashed", color="firebrick")
        + theme_minimal()
        + theme(figure_size=(8, 4))
        + labs(
            title="n_genes_by_counts with QC thresholds",
            x="Genes per cell",
            y="Cell count",
        )
    )
    plot_thresholds.show()
    plot_thresholds.save("../write/figures/01-qc-thresholds.png", dpi=300)

    adata_qc = adata_eda.copy()
    sc.pp.filter_cells(adata_qc, min_genes=200)
    sc.pp.filter_cells(adata_qc, max_genes=2500)
    sc.pp.filter_genes(adata_qc, min_cells=3)
    adata_qc = adata_qc[adata_qc.obs["pct_counts_mt"] < 5, :].copy()

    print(f"\nAfter QC: {adata_qc.n_obs} cells, {adata_qc.n_vars} genes")
    adata_qc.write("../checkpoints/adata-qc.h5ad")
    return (adata_qc,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Normalisation and Feature Selection

    - **Normalisation**: Total count normalisation to 10,000 + log1p transform.
    - **Highly variable genes**: Top 2000 with scanpy's default `seurat` flavour (operates on log-normalised data).
    - **Store raw**: Keep normalised data in `.raw` for later reference.
    - **HVG plot**: scanpy's mean-vs-dispersion built-in, plus a Plotnine version on the polars `var`.
    """)
    return


@app.cell
def _(
    adata_qc,
    aes,
    geom_point,
    ggplot,
    labs,
    pl,
    plt,
    sc,
    theme,
    theme_minimal,
):
    # normalisation, log-transformation, and variable feature detection
    adata_norm = adata_qc.copy()
    sc.pp.normalize_total(adata_norm, target_sum=1e4)
    sc.pp.log1p(adata_norm)
    adata_norm.raw = adata_norm # saving normalized, log-transformed data in raw before doing HVG subsetting
    sc.pp.highly_variable_genes(adata_norm, n_top_genes=2000)
    print(f"Highly variable genes: {adata_norm.var['highly_variable'].sum()}")

    # plotting highly variable genes
    sc.pl.highly_variable_genes(adata_norm, show=False)
    plt.savefig("../write/figures/02-hvg-scanpy.png", dpi=300, bbox_inches="tight")
    plt.close()

    var_pl = pl.from_pandas(
        adata_norm.var.reset_index().rename(columns={"index": "gene"})
    )
    plot_hvg = (
        ggplot(
            var_pl.to_pandas(),
            aes(x="means", y="dispersions_norm", color="highly_variable"),
        )
        + geom_point(alpha=0.4, size=0.6)
        + theme_minimal()
        + theme(figure_size=(7, 5))
        + labs(
            title="Mean expression vs normalised dispersion",
            x="Mean expression",
            y="Normalised dispersion",
            color="HVG",
        )
    )
    plot_hvg.show()
    plot_hvg.save("../write/figures/02-hvg-plotnine.png", dpi=300)

    adata_norm.write("../checkpoints/adata-normalized.h5ad")
    return (adata_norm,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Dimensionality Reduction

    - **Scaling**: Zero mean, unit variance per gene.
    - **PCA**: Compute 50 principal components.
    - **Plotnine PCA**: PC1 vs PC2 coloured by `n_genes_by_counts`.
    - **Scanpy variance ratio**: scree plot for PC count selection.
    """)
    return


@app.cell
def _(
    adata_norm,
    aes,
    geom_point,
    ggplot,
    labs,
    pl,
    plt,
    sc,
    scale_color_gradient,
    theme,
    theme_minimal,
):
    # scaling & dimensionality reduction
    adata_pca = adata_norm.copy()
    sc.pp.scale(adata_pca, max_value=10)
    sc.pp.pca(adata_pca, n_comps=50)

    # plotting pca with plotnine
    pca_df = pl.DataFrame(
        {
            "PC1": adata_pca.obsm["X_pca"][:, 0],
            "PC2": adata_pca.obsm["X_pca"][:, 1],
            "n_genes": adata_pca.obs["n_genes_by_counts"].values,
        }
    )
    plot_pca = (
        ggplot(pca_df.to_pandas(), aes(x="PC1", y="PC2", color="n_genes"))
        + geom_point(alpha=0.5, size=0.5)
        + scale_color_gradient(low="lightblue", high="darkred")
        + theme_minimal()
        + theme(figure_size=(8, 6))
        + labs(title="PCA: PC1 vs PC2 coloured by n_genes", x="PC1", y="PC2")
    )
    plot_pca.show()
    plot_pca.save("../write/figures/03-pca-plotnine.png", dpi=150)

    # plotting variance ratio per pc
    sc.pl.pca_variance_ratio(adata_pca, n_pcs=50, log=True, show=False)
    plt.savefig(
        "../write/figures/03-pca-variance-ratio.png", dpi=300, bbox_inches="tight"
    )
    plt.close()
    return (adata_pca,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Clustering and Visualisation

    - **Neighbours**: Build kNN graph (`n_neighbors=10`, `n_pcs=40`).
    - **UMAP**: Compute 2D embedding.
    - **Leiden**: Cluster at resolution 0.5.
    - **Scanpy UMAP**: native plot with on-data labels.
    - **Plotnine UMAP**: custom styling, polars-driven dataframe.
    """)
    return


@app.cell
def _(
    adata_pca,
    aes,
    geom_point,
    ggplot,
    labs,
    pl,
    plt,
    sc,
    theme,
    theme_minimal,
):
    # further dimensionality reduction and leiden clustering
    adata_clu = adata_pca.copy()
    sc.pp.neighbors(adata_clu, n_neighbors=10, n_pcs=40)
    sc.tl.umap(adata_clu)
    sc.tl.leiden(adata_clu, resolution=0.5)
    print(f"Number of clusters: {adata_clu.obs['leiden'].nunique()}")

    # umap viz (scanpy)
    sc.pl.umap(
        adata_clu,
        color=["leiden"],
        legend_loc="on data",
        title="Leiden Clusters",
        show=False,
    )
    plt.savefig(
        "../write/figures/04-umap-clusters-scanpy.png", dpi=150, bbox_inches="tight"
    )
    plt.close()

    # umap viz (plotnine)
    umap_df = pl.DataFrame(
        {
            "UMAP1": adata_clu.obsm["X_umap"][:, 0],
            "UMAP2": adata_clu.obsm["X_umap"][:, 1],
            "cluster": adata_clu.obs["leiden"].astype(str).values,
        }
    )
    plot_umap = (
        ggplot(umap_df.to_pandas(), aes(x="UMAP1", y="UMAP2", color="cluster"))
        + geom_point(alpha=0.6, size=0.5)
        + theme_minimal()
        + theme(figure_size=(8, 8))
        + labs(title="UMAP: Leiden Clusters")
    )
    plot_umap.show()
    plot_umap.save("../write/figures/04-umap-clusters-plotnine.png", dpi=150)

    adata_clu.write("../checkpoints/adata-clustered.h5ad")
    return (adata_clu,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Marker Gene Analysis

    - **Differential expression**: Wilcoxon rank-sum test per cluster.
    - **Scanpy dotplot**: canonical PBMC markers across clusters.
    - **Scanpy matrixplot**: mean-expression heatmap of the top markers per cluster.
    - **Polars**: tidy top-markers table written to disk.
    """)
    return


@app.cell
def _(adata_clu, pl, plt, sc):
    # creating a copy for marker genes
    adata_mark = adata_clu.copy()

    # DEA analysis
    sc.tl.rank_genes_groups(
        adata_mark, groupby="leiden", method="wilcoxon", key_added="wilcoxon"
    )

    # marker genes to plot
    marker_genes = [
        "IL7R", "CD79A", "MS4A1", "CD8A", "CD8B", "LYZ", "CD14", "LGALS3",
        "S100A8", "GNLY", "NKG7", "KLRB1", "FCGR3A", "MS4A7", "FCER1A",
        "CST3", "PPBP",
    ]

    # dotplot (scanpy)
    sc.pl.dotplot(
        adata_mark, marker_genes, groupby="leiden", dendrogram=True, show=False
    )
    plt.savefig(
        "../write/figures/05-marker-dotplot.png", dpi=150, bbox_inches="tight"
    )
    plt.close()

    # saving top markers table
    top_markers_pl = pl.concat(
        [
            pl.from_pandas(
                sc.get.rank_genes_groups_df(
                    adata_mark, group=str(i), key="wilcoxon"
                ).head(5)
            ).with_columns(pl.lit(str(i)).alias("cluster"))
            for i in range(adata_mark.obs["leiden"].nunique())
        ]
    )
    top_markers_pl.write_csv("../write/tables/05-top-markers-per-cluster.csv")

    # extracting top marker genes for matrixplot
    top_marker_genes = (
        top_markers_pl
        .group_by("cluster", maintain_order=True)
        .agg(pl.col("names").head(5))
        .explode("names")["names"]
        .unique(maintain_order=True)
        .to_list()
    )

    # matrixplot
    sc.pl.matrixplot(
        adata_mark,
        var_names=top_marker_genes,
        groupby="leiden",
        dendrogram=True,
        cmap="viridis",
        standard_scale="var",
        show=False,
    )
    plt.savefig(
        "../write/figures/05-marker-matrixplot.png", dpi=150, bbox_inches="tight"
    )
    plt.close()

    adata_mark.write("../checkpoints/adata-final.h5ad")
    return (adata_mark,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Summary

    - **Final dataset**: Counts after QC + normalisation + clustering + marker analysis.
    - **Cluster composition**: Polars aggregation of cells per Leiden cluster.
    - **Session info**: Package versions for reproducibility.
    """)
    return


@app.cell
def _(
    adata_mark,
    aes,
    geom_bar,
    ggplot,
    labs,
    np,
    pl,
    plt,
    sc,
    theme,
    theme_minimal,
):
    print("=== Analysis Summary ===")
    print(f"Final dataset: {adata_mark.n_obs} cells x {adata_mark.n_vars} genes")
    print(f"Clusters identified: {adata_mark.obs['leiden'].nunique()}")
    print(f"Highly variable genes: {adata_mark.var['highly_variable'].sum()}")

    cluster_comp = (
        pl.from_pandas(adata_mark.obs)
        .group_by("leiden")
        .agg(pl.len().alias("n_cells"))
        .sort("leiden")
    )
    print("\n--- Cluster Composition ---")
    print(cluster_comp)

    # Visualise cluster composition with plotnine
    plot_cluster_comp = (
        ggplot(cluster_comp.to_pandas(), aes(x="leiden", y="n_cells", fill="leiden"))
        + geom_bar(stat="identity", color="black", alpha=0.7)
        + theme_minimal()
        + theme(figure_size=(8, 5), legend_position="none")
        + labs(title="Cluster Composition", x="Leiden Cluster", y="Number of Cells")
    )
    plot_cluster_comp.show()
    plot_cluster_comp.save("../write/figures/06-cluster-composition.png", dpi=300)

    cluster_comp.write_csv("../write/tables/06-cluster-composition.csv")

    print("\n=== Package Versions ===")
    print(f"scanpy: {sc.__version__}")
    print(f"polars: {pl.__version__}")
    print(f"matplotlib: {plt.matplotlib.__version__}")
    print(f"numpy: {np.__version__}")
    return


if __name__ == "__main__":
    app.run()
