# Portable environment

Validated runtime: Linux x86_64, Ubuntu 22.04, R 4.4.3; Matrix 1.7.3, jsonlite 2.0.0, digest 0.6.37; OpenBLAS 0.3.29 and LAPACK 3.12.0. Base/recommended R namespaces used include methods, stats, utils, graphics, grDevices, datasets and compiler. Inference does not require Seurat, Scanpy, Python, a GPU, or the research Conda environment.

`conda-linux-64.explicit.txt` pins the actual 93-package transitive Conda dependency closure of r-base/r-matrix/r-jsonlite/r-digest, including required libraries. It contains artifact URLs and MD5s; conda-package-manifest.json additionally records available SHA256s, builds, dependencies, licenses and platform. `environment.yml` is a concise version-pinned alternative but does not lock transitive builds as strictly as the explicit file.

## Internet-connected Linux target

Install Conda through your organization's usual process, then run the shipped install_environment.sh with a NEW absolute prefix. It refuses an existing environment and does not modify it. Exact lock installation requires its repository URLs to remain reachable. This installation script was prepared from the observed installed records; creation of a new online environment was **not performed on the research server**. Do not claim a newly solved environment or another physical machine was already tested.

Activate the created environment or put its bin directory first on PATH. Use that environment's Rscript. Do not set R_HOME to the old server installation. `CAMERA_HOME` identifies the software directory, not the R environment.

## Offline target

The archive does not include Conda package artifacts or compiled R dependencies. Fully offline installation is **not provided or validated**. An administrator must separately provision a compatible environment or all exact dependency artifacts and test it. An explicit lockfile is not an offline environment archive.

## System and numerical assumptions

A compatible Linux x86_64 runtime/loader and glibc are required; the exact dependency and virtual-package requirements are recorded in the lock manifest. x86_64 was tested; ARM, Windows, macOS and older glibc combinations were not. Native tar/gzip are used to extract the archive; bash and Conda are only needed by the installation helper. Normal inference requires R and its declared packages, not strace or Python.

Set OPENBLAS_NUM_THREADS=1 and OMP_NUM_THREADS=1 for reproducible resource use. They are recommended, not mandatory input parameters. Tested relocations share the validated host R/BLAS environment. Different CPU/BLAS/R versions can change floating-point rounding; run the checker and numerical smoke tests on the target. Labels must remain identical for shipped probes. Numerical comparison tolerance 1e-10 is much tighter than application-scale signal changes; it is not a license to alter statistical methods.

The runtime retains its limits: 5000 cells, 60000 genes, 2e6 stored entries, 64 MiB input/expanded text policy, 1 GiB estimated working memory, 32 MiB inference-reference limit. These are application guards, not an OS memory guarantee. A scheduler must bound concurrency, CPU and memory separately.
