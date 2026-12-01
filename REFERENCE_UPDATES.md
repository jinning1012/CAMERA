# Updating references

1. Use `inst/r/registry/REFERENCE_INVENTORY.json` to locate the reference ID and
   stable model file under `inst/r/references/store/`.
2. Replace or add compatible RDS models in the package source before building.
   For CAMERA-S, update both native references and their corresponding mapping
   together. CAMERA-A requires the complete common-space bundle and region maps.
3. Update `inst/r/configs/development_registry.json` and the relevant backend
   configuration when IDs, versions, genes, labels, regions or paths change.
   Stored gene/label order is a calculation contract, not a checksum.
4. No file/component checksum pins, historic snapshots or upstream audit files
   are required. Do not add large construction objects as runtime dependencies.
5. Build and test the package, then reinstall/restart the R service. Do not modify
   an installed reference while annotation jobs are running.

Numerically incompatible U/Z/T, centers, mappings, identities or gene orders are
still rejected. Current method-specific dimensions/scientific contracts remain;
changing model architecture requires updating the adapter and its tests as well.
Changing reference contents can legitimately change predictions; the shipped
expected-result fixtures describe this release and must be reviewed for new models.
Hashes calculated in result manifests are observations, not fixed approval lists.
