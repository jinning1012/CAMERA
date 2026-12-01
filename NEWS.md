# CAMERA 3.0.1

- Separated construction/history-only resources from computational references.
- Removed fixed file/component checksum gates; retained model compatibility checks.
- Stable reference filenames and documented reference update workflow.
- Preserved annotation calculations and legacy marker/clustering APIs.
# CAMERA 3.0.0

- Added run_camera() with the four frozen website inference methods and pinned local references.
- Added camera_marker() as an argument-preserving wrapper around camera().
- Retained camera_cluster(), camera(), and legacy helper exports.
- Isolated inference from legacy imports and disabled writes inside installed resources.
- Added installation-level numerical regression and marker/clustering compatibility checks.
