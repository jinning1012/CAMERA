\name{run_camera}
\alias{run_camera}
\title{Annotate cells using frozen CAMERA references}
\usage{run_camera(count_matrix, method, species, tissue, output_dir,
  parameters = list(), reference_id = NULL)}
\arguments{
\item{count_matrix}{Raw integer counts, genes by cells, with unique gene symbols and cell names. A numeric matrix, dgCMatrix, dgTMatrix, or a list with format = "10x_mtx" and an absolute directory path.}
\item{method}{One of "CAMERA", "CAMERA-A", "CAMERA-T", "CAMERA-S".}
\item{species}{Query species, "human" or "mouse". CAMERA-T requires human.}
\item{tissue}{Reference tissue for CAMERA, CAMERA-A and CAMERA-S. For CAMERA-T, metadata only; use the actual tissue or "cross_tissue_endothelial". This argument remains required.}
\item{output_dir}{A new job directory under an existing writable parent, outside the installed package. Existing directories are not overwritten.}
\item{parameters}{Named list. CAMERA-A uses anatomical_region and mapping_mode. CAMERA-T requires endothelial_only = TRUE and preselected endothelial cells. CAMERA-S requires reference_species and mapping_direction. See installed usage guide.}
\item{reference_id}{Registered reference ID. May be omitted only for an unambiguous standard CAMERA species/tissue pair.}}
\value{The website-compatible job result list, including ok, status, job_id, output_dir and output paths on success, or error on failure. Predictions and diagnostic information are written to output_dir. Check the ok field before using results.}
\description{Applies the website runtime in an isolated environment using package-local reference resources. No model construction is performed during inference.}
\details{Normalization uses all input genes before feature matching. Do not pre-normalize or restrict counts to marker genes. All four reference methods remain development resources; package installation does not establish external predictive accuracy. The installed resource files are read-only. CAMERA_HOME is not used by this package.}
\seealso{\code{\link{get_supported_options}}, \code{\link{camera_marker}}, \code{\link{camera_cluster}}}
\examples{
if (interactive()) {
  options <- get_supported_options()
  length(options$contexts)
}
}
