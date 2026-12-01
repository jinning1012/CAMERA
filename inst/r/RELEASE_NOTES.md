## Brain CAMERA-A full16 update

Human and mouse now each have 16 fitted regions in a coherent species-specific common space. Use `development.brain_camera_a.full16.human` or `development.brain_camera_a.full16.mouse`. The iteration cap is 2000. Full16 describes regional coverage; documented source-provenance exceptions and development-only status remain. See [current model details](BRAIN_CAMERA_A_FULL16_REPORT.md). 

# Historical portable-v1 release notes

Technical internal development package; no public redistribution clearance or production activation.

- Copied exact scientific core, immutable models/native references and required validation evidence; deduplicated by content hash.
- Adapted copied root discovery, internal configuration paths and input/output path resolution only. Public run_camera and main.R contracts preserved.
- Added validated CAMERA_HOME with source-based automatic discovery, external user outputs, internal path confinement, portable examples and schema descriptions. CLI/checker/smoke entries handle R --file whitespace encoding; a failed space-path installation probe was retained and corrected before release.
- Repacked deployment JSON and propagated actual deployment hashes while retaining scientific model identities.
- CAMERA-S historical reference-path binding uses lexical normalization plus unchanged native byte/component and mapping mathematical checks; no historical file access.
- Added environment lock, installation helper/checker, supported-options snapshot, synthetic fixtures/expected outputs, smoke tests and deployment documentation.

Verified: 73 execution checks, 58 completed file-access traces with no original-project calls, 44 numerical comparisons. Original runtime and all source resources unchanged. Models were not rebuilt.

Supported resources: 108 available logical resources; 154 available expanded contexts; disabled heart CAMERA-S remains disabled. CAMERA-A supports existing fitted and unseen behavior for cardiac and both brain species. Human brain retains the user-accepted nonconverged 2000-iteration model. All original scientific limitations and development status remain.

The final archive is created only after required relocation and numerical gates pass; archive checksum and final extraction/smoke evidence are provided alongside it. Testing used a compatible existing environment on one Linux host at multiple installation locations. Online installation into a new environment, fully offline installation, other OS/architectures and public redistribution rights remain unverified. See KNOWN_LIMITATIONS.md and REDISTRIBUTION_NOTICE.md.




Standard CAMERA selection update (2026-11-04): 92 references have unique species + tissue keys: 59 historical native, 24 cardiac regional, 3 brain regional full and 6 brain regional curated. Regions are passed directly as tissue; no anatomical_region parameter is used for standard CAMERA. reference_id is optional for standard CAMERA and, if supplied, must match the selected species/tissue. tissue="aorta" uses historical ultrafast; tissue="ascending aorta" uses the cardiac regional model with its original immutable aorta reference_id. Brain priority is regional full > historical ultrafast > regional curated. Model RDS files and scientific profiles are unchanged. Nonselected versions remain on disk and are recorded in registry/STANDARD_REFERENCE_SELECTION.json. CAMERA-A/T/S selectors and models are unchanged. All resources remain development-only.

CAMERA-T output label update (2026-11-04): cell_type, predicted_cluster_label, labels and derived exported labels now use "EC cluster N". Cluster IDs, subclasses and all numerical results are unchanged. The frozen reference retains its historical internal lookup strings and original checksum. Existing analysis outputs are preserved.
