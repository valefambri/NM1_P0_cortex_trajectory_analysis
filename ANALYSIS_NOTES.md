# Analysis decisions and manuscript mapping

## State composition

State fractions are calculated separately for each mouse. The denominator is
the number of cells from that mouse contained in the configured lineage states,
not the pooled number of cells across a genotype. The output includes individual
mouse values, group means and the KO-minus-WT difference in percentage points.

## Trajectory order

The order is not inferred from chronological sampling, because all samples were
collected at P0. Cluster order was assigned from marker-gene identity and the
expected progression of the corresponding lineage:

- excitatory: progenitor -> migrating -> synaptogenic -> postmitotic;
- interneuron: progenitor -> migrating -> postmitotic;
- astrocyte: progenitor -> synaptogenic and progenitor -> homeostatic.

The configured state map must be checked against `cluster_markers.csv` whenever
DECIPHER is fitted again. Claims should describe differences across represented
states or along the inferred trajectory rather than a directly measured
maturation rate.

## NMF selection

NMF is an exploratory decomposition of DECIPHER-imputed expression. Modules are
ranked by the absolute difference in mean cell-level activity between genotypes.
The modules used in the manuscript are fixed in `config/manuscript.yaml`:

- excitatory module 6;
- interneuron module 5;
- astrocyte module 3, fitted independently for each branch.

Astrocyte module 3 was prioritized based on both its condition divergence and
the biological coherence of its lineage-development genes; it was not selected
solely as the largest numerical difference. Module activities are not treated as
biological-replicate-level inferential statistics.

## Gene ranking and GO

For each selected module, the 50 highest-loading genes are ranked by delta-AUC:
the area under the absolute WT-versus-KO difference in mean expression across
25 equal-width pseudotime bins, using the exact `np.digitize` behavior of the
source notebook. The top 30 are exported for GO enrichment and
the top 12 are displayed. The tested 2,000-HVG set is exported as the enrichment
background.

## Replicate-level validation

The displayed 12-gene set is evaluated independently from observed counts.
Counts are summed by mouse, normalized to log2(CPM + 1), standardized per gene,
and averaged. Scores are calculated across the full lineage and within each
state. Mouse-state combinations containing fewer than 50 cells are retained in
the source table but excluded from score calculation.

This analysis distinguishes two non-exclusive explanations for a lineage-wide
difference:

1. different proportions of cells occupying the represented states; and
2. different expression within comparable states.

