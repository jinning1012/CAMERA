# CAMERA

![CAMERA overview](man/figures/Figure1_overview.png)

CAMERA (Cell Annotation using Metabolic genes and Regulators) is a framework for
resolving cell identity across diverse biological contexts. It combines metabolic genes and
transcription factors in a META-TF representation to project query cells into
reference-defined spaces. Its four modes support cross-dataset (CAMERA-D),
cross-anatomy (CAMERA-A), cross-tissue (CAMERA-T), and cross-species (CAMERA-S)
annotation.

## Core functions

The CAMERA R package provides three main functions:

- `run_camera()`: Reference-guided annotation through the four CAMERA modes.
- `camera_marker()`: Marker-gene detection and optional annotation using supplied marker lists.
- `camera_cluster()`: Graph-based iterative clustering of single-cell expression data.

## Install

R >= 4.0 and a C++17 compiler are required. On a new machine first install the
non-CRAN dependencies (internet access required):

```r
install.packages(c("remotes", "BiocManager"))
BiocManager::install("ComplexHeatmap")
remotes::install_github("immunogenomics/presto")
# Install the current GitHub version:
remotes::install_github("jinning1012/CAMERA", dependencies = NA)
# Or install a downloaded source folder:
# remotes::install_local("/path/to/CAMERA", dependencies = NA)
```

The package name CAMERA also exists in Bioconductor. Install this source explicitly
and use a separate R library if the unrelated package is already needed.
Linux is the validated platform; new Windows/macOS installations remain untested.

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

The package includes 109 computational reference/mapping files (about 99 MB).
All previously available methods, species, tissues and fitted/unseen brain or
heart CAMERA-A modes are retained. Updating models requires compatible schemas,
gene order, label order, dimensions and matched projections/mappings.

No fixed file or component hash is required to run a model. Stable reference-ID
filenames are listed in `r/registry/REFERENCE_INVENTORY.json`; see
`REFERENCE_UPDATES.md`. Observed hashes in job outputs provide provenance only.
Input/configuration changes during one read can still be rejected to avoid an
inconsistent job. Structural and numerical model checks remain active.

The package's resource limits remain 5,000 cells, 2 million nonzero entries and
64 MiB input/expanded text; the separately deployed website is not modified by
this package release. No environment or reference is downloaded during inference.

## GitHub distribution

Commit source files, not `.development/`, build archives or compiled objects;
`.gitignore` excludes these. Attach built archives to Releases if needed.
Code is covered by the declared license. Upstream reference redistribution
status remains as described in `inst/r/REDISTRIBUTION_NOTICE.md`; this technical
cleanup does not provide new public redistribution permissions.

## Our group

Visit [our group website](https://sqsun.github.io/) to learn more about our research.
