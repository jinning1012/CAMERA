# CAMERA package usage

```r
library(CAMERA)
out <- tempdir() # Or an existing writable directory outside the installed package.

# Standard CAMERA: tissue-specific reference.
res <- run_camera(counts, "CAMERA", "human", "lung", file.path(out, "lung_001"),
  reference_id = "candidate.ultrafast_atlas.human__lung")

# Heart CAMERA-A: fitted region.
res <- run_camera(counts, "CAMERA-A", "human", "heart", file.path(out, "mitral_001"),
  parameters = list(anatomical_region = "mitral_valve", mapping_mode = "auto"),
  reference_id = "development.cardiac_camera_a.human.heart.20261027.v1")

# Heart CAMERA-A: unseen region.
res <- run_camera(counts, "CAMERA-A", "human", "heart", file.path(out, "san_001"),
  parameters = list(anatomical_region = "sinoatrial_node", mapping_mode = "unseen_identity"),
  reference_id = "development.cardiac_camera_a.human.heart.20261027.v1")

# Brain CAMERA-A: human and mouse each contain 16 fitted regions.
res <- run_camera(counts, "CAMERA-A", "human", "brain", file.path(out, "brain_001"),
  parameters = list(anatomical_region = "frontal_cortex", mapping_mode = "auto"),
  reference_id = "development.brain_camera_a.full16.human")
# Mouse: species="mouse", reference_id="development.brain_camera_a.full16.mouse".
# Truly unseen brain region: anatomical_region="substantia_nigra", mapping_mode="unseen_identity".

# CAMERA-T: already selected human endothelial cells, raw counts.
res <- run_camera(counts, "CAMERA-T", "human", "cross_tissue_endothelial",
  file.path(out, "ec_001"), parameters = list(endothelial_only = TRUE),
  reference_id = "development.camera_t.ec323.model2.full.20261028.v1")

# CAMERA-S: mouse query to human reference.
res <- run_camera(counts, "CAMERA-S", "mouse", "bone marrow", file.path(out, "cross_001"),
  parameters = list(reference_species = "human", mapping_direction = "mouse_to_human"),
  reference_id = "development.camera_s.bone_marrow.linear_raw.v1")
stopifnot(res$ok)

# Clustering and marker analysis are independent of frozen-reference annotation.
cl <- camera_cluster(counts)
ids <- cl$final_cluster[match(colnames(counts), cl$cell.id)]
mk <- camera_marker(counts, cluster.id = ids, num.core = 1)
# Optional markers=list(TypeA=c("GENE1","GENE2"), ...) enables legacy marker-based annotation.
```

Do not normalize or subset genes before run_camera(). Use distinct job directories. Full models are not trained at annotation time. The stored predictions are in predictions.rds; annotations.csv and summary.json provide tabular output and diagnostics. Check res$ok before consuming outputs. Marker analysis has its own historical filtering and normalization behavior and requires at least three retained clusters; it is not interchangeable with run_camera().
