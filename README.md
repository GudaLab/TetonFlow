# TetonFlow

TetonFlow is a browser-based R Shiny application for spatial cytoprofiling runs from the Element Biosciences AVITI24 with the Teton workflow. It reads the Cells2Stats output, in which RNA, protein, phospho-protein and Cell Painting morphology are measured in the same cells, and takes a run through quality control, normalization, clustering, differential analysis, phospho signalling, spatial statistics, morphology and enrichment, without writing code. It is designed for biologists who do not have programming experience.

TetonFlow is one of the six [SpatioProfiler](https://github.com/GudaLab/SpatioProfiler) applications ([XeniumFlow](https://www.gudalab-rtools.net/XeniumFlow), [MerscopeFlow](https://www.gudalab-rtools.net/MerscopeFlow), [CosmxFlow](https://www.gudalab-rtools.net/CosmxFlow), [GeomxFlow](https://www.gudalab-rtools.net/GeomxFlow), [TetonFlow](https://www.gudalab-rtools.net/TetonFlow), [VisiumFlow](https://www.gudalab-rtools.net/VisiumFlow)).

![TetonFlow workflow](docs/TetonFlow_workflow.jpg)

## Features

1. **Cytoprofiling Analysis**
    - **Data Upload**: a Cells2Stats run as a ZIP, its files one by one, or a built-in public run
    - **Quality Control**: cell area, assigned counts and guides; a stepwise filter
    - **Normalization**: batch-aware normalization of each assay
    - **Clustering and UMAP**: PCA, UMAP and Leiden or Louvain clusters
    - **Cell Annotation**: cell states from signalling-module scores
    - **Markers and DE**: markers of clusters or cell states
    - **Gene Plots**: feature, violin, dot and heatmap plots
    - **Condition Comparison**: contrasts for each assay, with the well as the unit
    - **Phospho Signaling**: phospho-protein to total-protein ratios by condition
2. **Spatial Analysis**
    - **Spatial Images**: stain images with the outline of every cell, coloured by cluster, condition or feature
    - **Spatial Statistics**: neighbourhood composition, local density, Ripley's L, Moran's I and Geary's C
    - **Morphology**: CellProfiler descriptors of the Cell Painting stains, compared between groups
3. **Advanced Analysis**
    - **Batch Comparisons**: every contrast within one batch, side by side
    - **Integrative Analysis**: variance shares across assays, morphology against signalling, composition
    - **Trajectory and Pseudotime**: Monocle 3 or a built-in graph pseudotime from a root group
    - **GO Enrichment, GSEA and Pathway Analysis**: against the measured panel
4. **Outputs**
    - Every figure can be downloaded as JPG, PNG, TIFF, PDF, SVG, BMP, EPS or PS, and every table as CSV.
    - **Bulk Downloads**: one ZIP with a folder for each menu, the run report, the console log and the session information; the analysis object and per-cell data.
    - **Run Log**: every step with its parameters, start time and duration, a live console and Cancel running analysis.
    - **Manual** and **Session Info** pages.

## Use TetonFlow online

TetonFlow is available at https://www.gudalab-rtools.net/TetonFlow

This website is free and open to all users and there is no login requirement.

## Launch TetonFlow locally

### Prerequisites

- R (>= 4.5; tested with R 4.6)
- Bioconductor (>= 3.22)
- Shiny (>= 1.11)
- RStudio (optional)

### Installation

Missing R packages are installed automatically the first time the app starts. To install them in advance, run this from the app folder:

```bash
Rscript setup/install_R_packages.R
```

[INSTALL.md](INSTALL.md) has the full installation guide, including the system libraries needed on Linux.

## Start the app

#### Option 1: Run directly from GitHub

Run the following code in RStudio or R:

```r
install.packages('shiny')
shiny::runGitHub('TetonFlow', 'GudaLab')
```

#### Option 2: Download the source code from GitHub and run

Download the code (Code > Download ZIP, or `git clone https://github.com/GudaLab/TetonFlow.git`), then run:

```r
library(shiny)
runApp('/path/to/TetonFlow', launch.browser = TRUE)
```

Replace `/path/to/TetonFlow` with the folder that holds `global.R`, `ui.R` and `server.R`.

## Usage

Open **Cytoprofiling Analysis > Data Upload**, upload your files or choose a built-in example, and follow the pages in the sidebar. Each page unlocks when the step it needs has finished. A detailed manual, with the result and run time of a reference run for every page, is under the **Manual** tab of the app (https://www.gudalab-rtools.net/TetonFlow).

## Input data

| Input | Contents |
| --- | --- |
| Cells2Stats output (.zip) | the run folder: per-cell tables, run manifest and panel description |
| Cells2Stats files | the same files, uploaded one by one |
| Stain images, optional | for the cell outlines and the cell gallery |

## Example datasets

- **HeLa, untreated vs lambda phosphatase**: Element public run ACE-3376 (RNA, protein, phospho-protein, Cell Painting); [preprint](https://doi.org/10.1101/2025.05.03.651997)
- **A549, IL-1β time course × CRISPR screen**: Element public run WHTF-1078 (protein, phospho-protein, Cell Painting, guides); [dataset](https://www.elementbiosciences.com/resources/dataset-direct-in-sample-sequencing-optical-pooled-screening), [preprint](https://doi.org/10.1101/2025.10.11.681797)

The examples are not stored in this repository. The first time one is chosen, TetonFlow shows that it is downloading, with a progress bar, downloads it once from https://www.gudalab-rtools.net/TetonFlow/example/ and keeps it in `example_data/`. Later runs load it at once.

## Tested platforms

Windows 10 and 11, and Linux.

## Citation

A paper describing TetonFlow and the SpatioProfiler suite is in preparation. Until it is published, please cite this repository:

Jagadesan S, Guda C. TetonFlow (2026). https://github.com/GudaLab/TetonFlow

## Developers

Sankarasubramanian Jagadesan and Babu Guda, University of Nebraska Medical Center. Part of [Gudalab-Rtools](https://www.gudalab-rtools.net).

Questions and bug reports: please open an issue in this repository.

## License

This project is licensed under the GPL-3.0 License - see the [LICENSE](LICENSE)
