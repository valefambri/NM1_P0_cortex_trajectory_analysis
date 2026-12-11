# Data files

The raw and processed AnnData objects are not version-controlled.

Place the six broad-annotated library objects in `libraries/` and match their
filenames to the sample manifest in
`notebooks/00_harmony_integration_and_cell_proportions.ipynb`.

The integration notebook generates:

```text
nm1_p0_cortex_integrated_annotated.h5ad
```

The downstream fitting script generates lineage-specific DECIPHER checkpoints
under `checkpoints/`; these are analysis intermediates rather than integration
inputs.

