# Data files

The raw and processed AnnData objects are not version-controlled.

Expected files:

```text
nm1_p0_cortex_integrated_annotated.h5ad
checkpoints/
  astrocyte_decipher.h5ad
  excitatory_decipher.h5ad
  interneuron_decipher.h5ad
```

The checkpoint must retain exactly the same genes used to train DECIPHER. Never
remove genes from a trained checkpoint before calling DECIPHER imputation.

