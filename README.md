# CAMERA

A cleaned raw-count CAMERA package for unique marker detection, cell-type prediction, and Rcpp-based subclustering.

## Main changes

- Removed the old `camera.object.R` object class.
- Removed the old multimodal dispatch path.
- Merged the UDE core and raw-count CAMERA wrapper into `R/camera_marker.R`.
- Kept the Rcpp clustering backend under `src/`.
- Removed absolute `Rcpp::sourceCpp(...)` calls; C++ routines are registered through package installation.

## Main functions

- `camera()` / `camera.default()`: raw-count marker detection and optional marker-based prediction.
- `camera_cluster()`: raw-count preprocessing, graph construction, iterative clustering, and final cluster merging.
- `FindAllUniqueMarkers()`, `ComputeGeneScore()`, `ComputePrediction()`: lower-level marker functions.
