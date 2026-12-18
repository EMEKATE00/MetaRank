# MetaRank

**Consensus ranking of gene lists from multiple studies, as a standalone R/Shiny app.**

[![DOI](https://img.shields.io/badge/DOI-10.34133%2Fcsbj.0157-blue)](https://doi.org/10.34133/csbj.0157)
![R](https://img.shields.io/badge/R-4.6-276DC3?logo=r)
![Bioconductor](https://img.shields.io/badge/Bioconductor-3.23-1a81c2)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

![MetaRank interface](www/images/metarank_overview.png)

MetaRank combines several ranked gene lists (for example, differential expression results from independent studies) into a single consensus ranking, and can run an over-representation analysis on the top consensus genes.

MetaRank is one of the two tools of the **[MetaOmixTools](https://github.com/EMEKATE00/MetaOmixTools)** suite (the other is [MetaEnrich](https://github.com/EMEKATE00/MetaEnrichGO)). This repository runs the MetaRank module on its own, for users who only need this tool. The module code in `modules/metarank/` is identical to the suite's.

- **Use it online (full suite):** <https://bioinfo.cipf.es/metaomixtools>
- **Paper:** Computational and Structural Biotechnology Journal, 2026 ([doi:10.34133/csbj.0157](https://doi.org/10.34133/csbj.0157))

## Features

- **Weighted lists** (gene + statistic such as p-value or logFC) → Rank Product ([`RankProd`](https://bioconductor.org/packages/RankProd/)), basic or advanced (with study origin), with options for ranking direction and missing values (impute, ignore, penalize)
- **Unweighted lists** (ordered gene vectors) → Robust Rank Aggregation ([`RobustRankAggreg`](https://cran.r-project.org/package=RobustRankAggreg))
- **Optional enrichment** of the top consensus genes against GO, KEGG, Reactome or a custom annotation file ([`clusterProfiler`](https://bioconductor.org/packages/clusterProfiler/))
- **Outputs:** consensus table, heatmap, UpSet plot, excluded-genes report, enrichment table and plots
- **Organisms:** *Homo sapiens*, *Mus musculus*, *Rattus norvegicus*; **gene IDs:** SYMBOL, ENTREZID, ENSEMBL
- **Reproducibility:** export/import of analysis parameters as JSON (with SHA-256 hashes of the input files) and a self-contained HTML report
- Example data, in-app user guide and FAQ

## Running locally

Requirements: **R ≥ 4.6** and **Bioconductor 3.23** (versions used for the published instance; see `get_versions.R`).

```r
install.packages(c(
  "shiny", "bslib", "shinyjs", "shinyWidgets", "shinycssloaders", "shinyBS",
  "DT", "plotly", "ggplot2", "UpSetR", "RColorBrewer", "viridis",
  "dplyr", "tidyr", "data.table", "jsonlite", "digest", "base64enc",
  "markdown", "magick", "processx", "R.utils", "zip",
  "RobustRankAggreg", "metap", "msigdbr", "BiocManager"
))
BiocManager::install(c(
  "RankProd", "clusterProfiler", "ReactomePA", "reactome.db",
  "org.Hs.eg.db", "org.Mm.eg.db", "org.Rn.eg.db"
))
```

From the repository root (the app uses paths relative to it):

```r
shiny::runApp(".")
```

Turn on **Use example data?** and press **Run** to try it with the bundled lung cancer gene lists (GSE10072, GSE19188, GSE63459, GSE75037).

## Repository structure

```text
app.R                          # Standalone entry point (navbar, user guide, FAQ, contact)
modules/
├── shared/                    # Download menus, JSON parameters, HTML reports (shared with the suite)
└── metarank/
    ├── mod_metarank.R         # Shiny module (UI + server), identical to the suite
    ├── R/                     # RankProd / RRA wrappers and ORA
    ├── example_data/          # Example lists loaded by the app
    │   └── extra_2025/        # Additional example datasets from the 2025 version (not loaded by the app)
    ├── database_annotations/  # Copy of the annotation tables kept with the module
    └── www/                   # Module styles and example outputs
database_annotations/          # Annotation tables read by the app (GO/KEGG/Reactome) + get_annotations.R
*.qmd, www/*.html              # Help pages (Quarto sources and rendered HTML)
www/standalone.css             # Page layout (same rules as the suite)
tests/                         # Manual test helpers
```

## Citation

> Grillo-Risco R, Kupchyk Tiurin M, Perpiñá-Clérigues C, Cordero Felipe FJ, Lozano Juárez S, Iglesia-Vayá M, García-García F. **MetaOmixTools: A User-Friendly Web Suite for Meta-analysis of Ranked Features and Functional Enrichment.** *Computational and Structural Biotechnology Journal*. 2026;35:0157. doi:[10.34133/csbj.0157](https://doi.org/10.34133/csbj.0157)

## Authors

Developed at the **Bioinformatics and Biostatistics Unit, Prince Felipe Research Center (CIPF)**, Valencia, Spain, as part of MetaOmixTools. Repository maintained by [Maksym Kupchyk Tiurin](https://github.com/EMEKATE00).

## License

[MIT](LICENSE)
