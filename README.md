# NM1 P0 cortex single-cell trajectory analysis

Reproducible code for Harmony integration, cell-type composition, DECIPHER
trajectory, NMF module, delta-AUC and replicate-level observed-count analyses
used for the NM1 P0 cerebral-cortex manuscript.

The repository contains the manuscript-relevant analyses for:

- excitatory neurons and intermediate progenitors;
- cortical interneurons and interneuron progenitors;
- cycling glia and astrocytes, including the synaptogenic and homeostatic
  branches.

Microglia are included during DECIPHER fitting as a transcriptionally distinct
negative-control population, but are excluded from lineage-specific NMF and
module-score analyses.

## Analysis logic

1. **Integration and annotation:** six P0 cortex libraries are integrated with
   Harmony using biological replicate (`batch`) as the integration variable.
   Cell-type annotations are checked with canonical markers and refined with
   targeted reclustering and CellTypist.
2. **Cell-type composition:** cell frequencies are calculated within each
   biological replicate, followed by replicate-level genotype comparisons.
3. **DECIPHER fitting:** raw observed counts are used to learn the latent space.
4. **State assignment and trajectory order:** clusters are annotated using
   marker genes and ordered according to the state maps in
   `config/manuscript.yaml`.
5. **NMF:** NMF is fitted to library-size-normalized and log-transformed
   DECIPHER-imputed expression for the 2,000 most variable genes.
6. **Module prioritization:** cell-level module activity is used as an
   exploratory prioritization step. The manuscript modules are fixed explicitly
   in the configuration file.
7. **Gene ranking:** the 50 highest-loading genes from the selected module are
   ranked by the area under the absolute WT-versus-KO expression-difference
   curve across 25 pseudotime bins. The top 30 are exported for GO analysis and
   the top 12 are used for figures.
8. **Biological-replicate check:** the displayed 12-gene set is re-evaluated
   from observed counts aggregated by mouse, both across the complete lineage
   and within adequately sampled states.

DECIPHER training, imputation and NMF are deliberately separated. Genes are
never removed from a trained DECIPHER object before imputation; genotype-marker
genes are excluded only from the downstream NMF copy. This prevents a mismatch
between the number of features expected by the trained neural network and the
number stored in the AnnData object.

## Integration input and output

The upstream workflow is provided in:

```text
notebooks/00_harmony_integration_and_cell_proportions.ipynb
```

It reads the six broad-annotated library objects listed in the notebook sample
manifest from `data/libraries/`. Adjust only the filenames in that manifest if
the local names differ. The notebook writes the integrated object directly to:


```text
data/nm1_p0_cortex_integrated_annotated.h5ad
```

The object must contain:

| Location | Key | Meaning |
|---|---|---|
| `.obs` | `ann_broad` | broad cell-type annotation |
| `.obs` | `batch` | biological-replicate/mouse identifier |
| `.obs` | `condition` | `WT` or `NM1 KO` |
| `.layers` | `counts` | raw observed counts |
| `.layers` | `l1p` | normalized log-transformed expression used for marker inspection |

This is the input expected by the downstream DECIPHER/NMF scripts.
 
## Data availability

Raw single-cell RNA-seq data and processed gene–cell count matrices, feature files and barcode files for all six biological replicates are available through the NCBI Gene Expression Omnibus under accession [GSE358651](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE358651). Large sequencing and AnnData files are not distributed through this GitHub repository.

## Installation

The analysis used Python 3.11, Scanpy 1.11.3 and `scdecipher` 0.1.2. Create the
environment with:

```bash
conda env create -f environment.yml
conda activate nm1-trajectory
pip install -e .
```

For GPU execution, install the PyTorch build matching the CUDA version on the
compute node. The supplied environment is a reconstructed, pinned installation
target. To lock the exact historical `vf_env3` environment, activate it on the
HPC and run:

```bash
bash scripts/export_exact_environment.sh environment_lock
```

Commit the resulting text/YAML files, except any site-specific credentials or
private paths. The
`scripts/export_session_info.py` records the versions and hardware used for an
individual run.

## Running the workflow

### 1. Integrate, annotate and calculate cell-type proportions

Start Jupyter from the repository root, open
`notebooks/00_harmony_integration_and_cell_proportions.ipynb`, and run the
notebook from top to bottom. It stops after the replicate-level cell-type
composition analysis and writes the integrated AnnData object used below.

### 2. Fit and inspect DECIPHER

Run this only when generating a new lineage checkpoint from the integrated
object:

```bash
python scripts/01_fit_decipher.py --lineage astrocyte
python scripts/01_fit_decipher.py --lineage excitatory
python scripts/01_fit_decipher.py --lineage interneuron
```

This writes an immutable, full-feature DECIPHER checkpoint and cluster-marker
table. Inspect the marker table before accepting the configured biological state
map. Cluster numbers are properties of a fitted model and should not be assumed
to transfer to a newly trained model without marker validation.


### 3. Run the manuscript analyses

```bash
python scripts/02_run_manuscript_analysis.py --lineage astrocyte
python scripts/02_run_manuscript_analysis.py --lineage excitatory
python scripts/02_run_manuscript_analysis.py --lineage interneuron
```

For each trajectory, the script exports:

- per-mouse state composition and KO-minus-WT percentage-point differences;
- all NMF module loadings and cell-level condition differences;
- the selected module's top-50 delta-AUC ranking;
- top-30 genes and the tested-HVG background for GO analysis;
- top-12 lineage-wide and within-state observed-count scores;
- manuscript-oriented SVG plots and CSV source data.

### 4. GO enrichment

```bash
Rscript scripts/03_run_go_enrichment.R \
  results/excitatory/selected_path/top30_genes.csv \
  results/excitatory/selected_path/background_genes.txt \
  results/excitatory/selected_path/go_bp
```

The R script uses `clusterProfiler` and `org.Mm.eg.db`, with the HVGs tested in
the corresponding lineage as the background.

## Reproducibility

The effective stochastic parameters match the source notebook:

- DECIPHER seed: 0
- Leiden seed: 0
- NMF seed: 42
- NumPy/PyTorch seeds internal to DECIPHER: 0

Separate neural network fits can differ slightly across hardware or library
builds even with the same seed.

The repository preserves the notebook's original delta-AUC bin assignment,
including its treatment of cells at the exact maximum pseudotime. This is marked
as `legacy_auc_binning: true` in the configuration rather than silently changing
the published analysis.

## Repository structure

```text
notebooks/00_harmony_integration_and_cell_proportions.ipynb
config/manuscript.yaml              fixed manuscript parameters and state maps
scripts/01_fit_decipher.py          raw counts -> DECIPHER checkpoint
scripts/02_run_manuscript_analysis.py
scripts/03_run_go_enrichment.R
scripts/export_session_info.py
scripts/export_exact_environment.sh
src/nm1_trajectory/                 reusable analysis functions
tests/                              lightweight tests for ranking and scoring
```

