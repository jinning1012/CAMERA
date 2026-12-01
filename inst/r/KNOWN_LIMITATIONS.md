## Brain CAMERA-A full16 update

Human and mouse now each have 16 fitted regions in a coherent species-specific common space. Use `development.brain_camera_a.full16.human` or `development.brain_camera_a.full16.mouse`. The iteration cap is 2000. Full16 describes regional coverage; documented source-provenance exceptions and development-only status remain. See [current model details](BRAIN_CAMERA_A_FULL16_REPORT.md). 

# Known limitations

- This is development-only inference, not a production activation or a new scientific validation.
- Human and mouse brain CAMERA-A each contain 16 fitted regional mappings. Full16 denotes regional coverage, not all historical cohorts. Human pons and mouse pituitary have explicitly accepted normalization-provenance limitations. Current convergence is recorded in registry/BRAIN_CAMERA_A_FULL16_VALIDATION.json.
- Seen/unseen anatomical behavior, candidate restrictions, strict A/S/T feature coverage and standard CAMERA reference-only adaptation are unchanged.
- CAMERA-T requires preselected human ECs; its unthresholded state/subclass results are not calibrated confidence or validated general cell-type classification. Prototype benchmarks do not establish single-cell external accuracy.
- Historical heart CAMERA-S remains disabled. Unsupported species/tissues and unregistered ordinary references do not become available through packaging.
- Synthetic probes test computation and relocation, not biological generalization, SAN/brain biology or patient-level accuracy.
- Two relocation locations were tested on the same Linux x86_64 host and installed R/BLAS. A second physical computer or freshly installed network environment was not available for direct validation. Run the shipped checks on the recipient machine.
- Fully offline dependency installation is not supplied; Conda artifacts are not bundled. Internet repositories may later remove artifacts; keep an authorized dependency cache separately if needed.
- Embedded historical paths in byte-preserved models/evidence are provenance only, not operational dependencies. Public redistribution rights and provenance disclosure require separate review.
- Internal resources must stay inside the installation; arbitrary user input/output paths are allowed but website access controls and process resource limits remain the deployer's responsibility.




Standard CAMERA selection update (2026-11-04): 92 references have unique species + tissue keys: 59 historical native, 24 cardiac regional, 3 brain regional full and 6 brain regional curated. Regions are passed directly as tissue; no anatomical_region parameter is used for standard CAMERA. reference_id is optional for standard CAMERA and, if supplied, must match the selected species/tissue. tissue="aorta" uses historical ultrafast; tissue="ascending aorta" uses the cardiac regional model with its original immutable aorta reference_id. Brain priority is regional full > historical ultrafast > regional curated. Model RDS files and scientific profiles are unchanged. Nonselected versions remain on disk and are recorded in registry/STANDARD_REFERENCE_SELECTION.json. CAMERA-A/T/S selectors and models are unchanged. All resources remain development-only.
