# CAMERA

![CAMERA overview](man/figures/Figure1_overview.png)

CAMERA (Cell Annotation using MEtabolic genes and RegulAtors) is an atlas-based computational framework for resolving and transferring cell identities across diverse biological contexts. It integrates ontology-harmonized cell atlases, biologically interpretable META-TF representations, and four complementary transferable models:

- **CAMERA-D:** Resolves fine-grained cell identities across independent datasets, with particular gains for rare cell populations.
- **CAMERA-A:** Transfers cell identities across anatomical regions, including regions lacking matched references.
- **CAMERA-T:** Maps corresponding cellular identities across tissues while retaining tissue-specific specialization, as demonstrated in endothelial cells.
- **CAMERA-S:** Enables cross-species cell identity transfer despite limited conservation of identity-associated markers.

## Core functions

The CAMERA R package provides three main functions:

- `run_camera()`: Reference-guided annotation through the four CAMERA modes.
- `camera_marker()`: Marker-gene detection and optional annotation using supplied marker lists.
- `camera_cluster()`: Graph-based iterative clustering of single-cell expression data.

## Installation

### Requirements

- R (version 4.0.0 or later)
- A C++17-compatible build toolchain
- Internet access for package installation

### Install CAMERA from GitHub

First, install the required dependencies from Bioconductor and GitHub:

```r
install.packages(c("remotes", "BiocManager"))

BiocManager::install("ComplexHeatmap", update = FALSE, ask = FALSE)
remotes::install_github("immunogenomics/presto", upgrade = "never")
```

Then, install and load CAMERA:

```r
remotes::install_github("jinning1012/CAMERA", dependencies = NA,
                        upgrade = "never")

library(CAMERA)
```

CAMERA has been tested on Linux. Compatibility with Windows and macOS will be validated soon.

**Note:** This package is distinct from the CAMERA package for mass spectrometry data analysis available through Bioconductor. Please install CAMERA from the GitHub repository specified above. If both packages are required, use separate R library environments.

## Use

```r
library(CAMERA)
get_supported_options()
res <- run_camera(counts, "CAMERA-A", "human", "brain",
  file.path(tempdir(), "frontal_example"),
  parameters = list(anatomical_region = "frontal_cortex", mapping_mode = "auto"),
  reference_id = "development.brain_camera_a.full16.human")
stopifnot(res$ok)
markers <- camera_marker(counts, cluster.id = cluster_labels, num.core = 1)
clusters <- camera_cluster(counts)
```

Provide your own raw gene-symbol counts and cluster labels. Output folders must
be new and outside the installed package; their parent must exist.
See `system.file("USAGE.md", package="CAMERA")` for all four modes.


## Reference resources and updates

CAMERA reference resources and transferable models will be continuously updated to expand the coverage of cell types, tissues, anatomical regions, and species.

The latest reference inventory is available in [`REFERENCE_INVENTORY.json`](r/registry/REFERENCE_INVENTORY.json). For information on resource updates, newly available references, and update instructions, please refer to [`REFERENCE_UPDATES.md`](REFERENCE_UPDATES.md).

Additional resources, documentation, and tutorials are available through the [CAMERA web portal](https://sqsun.github.io/software.html).


## Our group

Visit [our group website](https://sqsun.github.io/) to learn more about our research.
