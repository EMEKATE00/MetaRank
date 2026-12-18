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

Works on Windows, macOS and Linux, from any folder you download it to.

**1. Requirements**

- [R](https://cran.r-project.org/) ≥ 4.6 (the published instance uses R 4.6 / Bioconductor 3.23)
- Optional: [RStudio](https://posit.co/download/rstudio-desktop/)
- Linux only: ImageMagick for the `magick` package, e.g. `sudo apt install libmagick++-dev`

**2. Download the repository**

```bash
git clone https://github.com/EMEKATE00/MetaRank.git
```

or click **Code → Download ZIP** on GitHub and unzip it anywhere.

**3. Install the R packages** listed in [`dependencies.csv`](dependencies.csv) (see [Dependencies](#dependencies); only missing ones are installed, and the first time can take a while)

```bash
cd MetaRank
Rscript install_dependencies.R
```

**4. Start the app**

```bash
Rscript -e "shiny::runApp('.', launch.browser = TRUE)"
```

Or, in RStudio, open `app.R` and click **Run App**. From any other R session you can also run `shiny::runApp("path/to/MetaRank")`: Shiny switches to the app folder, so all relative paths (annotation tables, example data, help pages) resolve correctly.

Turn on **Use example data?** and press **Run** to try it with the bundled lung cancer gene lists (GSE10072, GSE19188, GSE63459, GSE75037).

## Dependencies

All R packages are listed in [`dependencies.csv`](dependencies.csv): package, source (CRAN or Bioconductor), whether it is required, the version the app was tested with, and what it is used for. [`install_dependencies.R`](install_dependencies.R) reads that file, so the list and the installer always match.

```bash
Rscript install_dependencies.R --check   # show what is installed and what is missing
Rscript install_dependencies.R           # install the missing required packages
Rscript install_dependencies.R --all     # also install the optional packages
```

Only missing packages are installed; packages you already have are not updated. Their own dependencies are installed automatically.

**Required (30 packages)**

| Package | Source | Tested version | Used for |
|---|---|---|---|
| `shiny` | CRAN | 1.14.0 | Web application framework |
| `bslib` | CRAN | 0.11.0 | Page layout and theme (navbar, cards, sidebars) |
| `shinyjs` | CRAN | 2.1.1 | Show, hide and reset interface elements |
| `shinyWidgets` | CRAN | 0.9.1 | Extra input controls (switches and pickers) |
| `shinycssloaders` | CRAN | 1.1.0 | Loading spinners while results are computed |
| `shinyBS` | CRAN | 0.65.0 | Tooltips and pop-ups |
| `DT` | CRAN | 0.34.0 | Interactive results tables |
| `plotly` | CRAN | 4.12.0 | Interactive plots |
| `ggplot2` | CRAN | 4.0.3 | Plots |
| `dplyr` | CRAN | 1.2.1 | Data manipulation |
| `data.table` | CRAN | 1.18.4 | Fast reading of the annotation tables |
| `jsonlite` | CRAN | 2.0.0 | Export and import of analysis parameters (JSON) |
| `digest` | CRAN | 0.6.39 | SHA-256 hashes of input files for reproducibility |
| `base64enc` | CRAN | 0.1.6 | Embeds images in the self-contained HTML report |
| `htmltools` | CRAN | 0.5.9 | HTML building for the interface and reports |
| `htmlwidgets` | CRAN | 1.6.4 | Saves interactive plots as HTML files |
| `markdown` | CRAN | 2.0 | Renders Markdown text inside the app |
| `processx` | CRAN | 3.9.0 | Loaded by the modules (background processes) |
| `R.utils` | CRAN | 2.13.0 | General file and path utilities |
| `zip` | CRAN | 3.0.0 | Builds the example-data ZIP downloads (no external zip program needed) |
| `clusterProfiler` | Bioconductor | 4.20.0 | Over-representation analysis (ORA) |
| `RankProd` | Bioconductor | 3.38.0 | Rank Product meta-analysis (weighted lists) |
| `RobustRankAggreg` | CRAN | 1.2.1 | Robust Rank Aggregation (unweighted lists) |
| `UpSetR` | CRAN | 1.4.1 | UpSet plots of gene overlap between lists |
| `RColorBrewer` | CRAN | 1.1.3 | Colour palettes for plots |
| `viridis` | CRAN | 0.6.5 | Colour palettes for plots |
| `magick` | CRAN | 2.9.1 | Image handling when exporting plots (Linux: needs ImageMagick) |
| `msigdbr` | CRAN | 26.1.0 | Loaded by the MetaRank helper functions (MSigDB gene sets) |
| `org.Hs.eg.db` | Bioconductor | 3.23.1 | Human gene annotation |
| `org.Mm.eg.db` | Bioconductor | 3.23.0 | Mouse gene annotation |

<details>
<summary><b>Optional (10 packages)</b>: only needed to rebuild the annotation tables or run the benchmark script</summary>

| Package | Source | Tested version | Used for |
|---|---|---|---|
| `ReactomePA` | Bioconductor | 1.56.0 | rebuild annotation tables (database_annotations/get_annotations.R) |
| `reactome.db` | Bioconductor | 1.96.0 | rebuild annotation tables |
| `org.Rn.eg.db` | Bioconductor | 3.23.0 | rebuild annotation tables (database_annotations/get_annotations.R) |
| `GO.db` | Bioconductor | 3.23.1 | rebuild annotation tables |
| `AnnotationDbi` | Bioconductor | 1.74.0 | rebuild annotation tables |
| `KEGGREST` | Bioconductor | 1.52.2 | rebuild annotation tables |
| `biomaRt` | Bioconductor | - | rebuild annotation tables |
| `patchwork` | CRAN | 1.3.2 | figures of the concordance benchmark script |
| `scales` | CRAN | 1.4.0 | figures of the concordance benchmark script |
| `metap` | CRAN | 1.14 | concordance benchmark script |

</details>

Tested with R 4.6.2 and Bioconductor 3.23. A fresh installation with Bioconductor 3.24 was also verified for MetaRank. `ReactomePA` and `reactome.db` are not needed to run the app (Reactome enrichment uses the bundled tables in `database_annotations/`).

## Repository structure

```text
app.R                          # Standalone entry point (navbar, user guide, FAQ, contact)
install_dependencies.R         # Installs the missing R packages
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
