# Comments on "Nuclear myosin 1 couples chromatin regulation to the metabolic and structural maturation of developing neurons"

For Valentina. Covers the manuscript, the supplement, the Figure 4 source file, the trajectory repository and the three Decipher objects in the Drive folder. Line numbers refer to the manuscript PDF. The Figure 2 checks referred to below are written up in full in `review/reviewer_note_robustness.md` on the branch `review/robustness-check`, with their tables and figures in `review/robustness_check/`.

## Summary

The paper asks whether NM1, a chromatin-associated myosin already tied to mitochondrial gene expression, also shapes how neurons mature. The strongest answer the data support today is this: NM1 loss lowers MitoTracker signal in cultured neurons, changes the time course of neurite growth, and is accompanied in P0 cortex by lower expression of adhesion and synaptic genes in developing neurons.

That is an interesting result. What a reviewer will challenge is the step from these associations to "couples" and "coordinates", and the statistics behind several panels, where the unit of analysis is cells or neurites and the experiment has three animals or cultures per genotype.

Figure 2 was where this was most exposed, so I ran the missing checks on your objects. The outcome differs by lineage. The interneuron result holds at mouse level and should lead. The excitatory result holds for a selected set of genes, but not for the module or the four states as currently described. The astrocyte result needs the original fit before it can be judged. Points 1 to 5 say what to change; all of it can be done from existing data.

## What is strong

- **The interneuron programme holds at mouse level.** Of the 50 highest-loading genes of the interneuron module, 47 are lower in KO in raw counts and 27 are significantly lower in a per-mouse pseudobulk test. The module is recovered with 4 to 12 NMF components and with any one mouse removed. Of the three trajectory results, this is the best supported.
- **The per-mouse scores separate the genotypes.** On raw counts, all three KO mice score below all three WT mice for the figure genes in both the excitatory and the interneuron lineage. These plots are not yet in the paper.
- **The mitochondrial phenotype is the most consistent cellular result.** MitoTracker signal is lower in KO neurites and somata under both a Welch and a rank test at the neurite and soma level (Fig. 4h, i; I recomputed both from the source file), while TOM20 puncta density is unchanged. It connects directly to the earlier MEF work; point 7 covers what it still needs.
- **The neurite time course is the most original observation.** More outgrowth at DIV3 followed by less at DIV5 (Supp. Fig. S4h-p) is a specific, testable phenotype and fits the growth-cone proteins that stay high in KO cortex.
- **mRNA and protein are compared within the same tissue and stage.** The divergence for OXPHOS subunits (transcripts up, proteins down; Fig. 3g) is worth stating as a finding in its own right once the proteins are tested individually (point 9).

## Main points, each with a proposed alternative

### 1. Lead Figure 2 with the interneurons, and report them at mouse level

**The issue.** In Fig. 2e, h and k each bar is a difference between WT and KO cell means within pseudotime bins, and the error bar is the spread across bins. No panel of Figure 2 shows the three mice per genotype. Supp. Fig. S3j-l does draw each replicate as a thin line, as a mean z-score of the 12 selected genes along pseudotime, and there the WT and KO curves overlap for much of the excitatory and astrocyte trajectories. A reviewer will read the main figure as a weak effect resting on cells as replicates.

**What the check shows.** The interneuron result is stronger than the figure makes it look.

- Six of the 12 genes in Fig. 2h are significantly lower per mouse: *Lsamp*, *Foxp2*, *Ctnna2*, *Robo1*, *Dlg2* and *Kcnd2*. Across the module's 50 highest-loading genes the count is 27.
- Three of the nine genes named in the text (l. 245-246) do not pass: *Dcc*, *Meis2* and *Satb2*. *Dcc* ranks first in Fig. 2h, but its per-mouse fold change is −0.05 log2 (p = 0.73) and only one KO mouse falls below the WT range. In this lineage the bar length in Fig. 2h is a poor guide to the size of the difference in the counts (rank correlation 0.33).
- When the Decipher model is refitted, a module sharing 5 to 7 of the 12 genes is present each time, although the automatic selection then picks a different module. I identified it by its overlap with your genes, and this matched programme remained lower in KO in all four refits of the same mice. That is a robustness result and not an independent one: the same six animals supplied the gene selection, the matching and the direction check. The programme is the result; the exact list of 12 is not fixed.
- Interneuron progenitors make up 26.5%, 26.5% and 30.3% of the lineage in the KO mice against 15.7%, 17.1% and 22.6% in WT. This holds under every clustering I tried (four other random seeds and four refits of the model), all on the same cells and mice.

**Do instead.**
- Lead the single-cell section with the shared adhesion and synaptic programme in interneurons, and give less weight to the exact 12 genes.
- Add the per-mouse score panel and the mouse-level counts (27 of 50; 6 of 12) to Fig. 2 or its supplement.
- Name as examples only genes that pass the per-mouse test, and replace *Dcc*.
- Add the progenitor proportion with a per-mouse panel. Describe it as a larger share of progenitors at P0; one age cannot show a slower rate of maturation, and the proportion is sensitive to how much ganglionic eminence each dissection included.
- Keep the selection caveat in the sentence itself: the genes were chosen for differing between genotypes in these same mice, and with three against three a complete separation corresponds to an exact rank p of 0.1.

**Why it is better.** It replaces a model-smoothed, cell-level contrast with raw counts per animal, which is what the biological claim needs, and it puts the paper's strongest single-cell evidence first.

**Suggested wording.** "In the interneuron lineage, the most genotype-divergent module comprised adhesion, axon-growth and synaptic genes. Of its 50 highest-loading genes, 27 were significantly lower in NM1 KO in a per-mouse pseudobulk test, including *Lsamp*, *Foxp2*, *Robo1*, *Ctnna2*, *Dlg2* and *Kcnd2* (Fig. 2h). Because the module was selected for genotype divergence in the same animals, this test confirms the direction at mouse level and is not an independent replication. Progenitors made up a larger share of the lineage in each KO mouse than in any WT mouse."

### 2. Excitatory neurons: present the 12 genes as a selected set, and replace "top-weighted"

**The issue.** Your sentence, "Most top-weighted genes were reduced in NM1 KO along pseudotime" (l. 237-238), is rightly limited to a subset and does not claim that the module goes down. Two things in it still need correcting.

- The 12 genes are not the top-weighted ones. The analysis takes the module's 50 highest-loading genes and keeps the 12 whose WT and KO curves diverge most.
- The 12 genuinely belong to the module, but their direction does not describe it. Eleven of the 12 are lower in KO in raw counts, against 22 of the 50, and the module's mean activity is higher in KO. The S3j legend calls the curve the activity of the most divergent module, shown as the mean z-score of the top 12 genes; for this lineage those are different things.

The module itself is also less robust than in interneurons. Across the 4 to 12 NMF components I tested, it appears only with seven or more, a different module is selected when any of three mice is left out, and when the whole procedure is repeated on arbitrary groupings of the six mice, one grouping gives a larger difference (0.41 log2 CPM) than the true genotypes (0.33).

**What holds.** The selected genes are a credible result at lineage level. Seven of the 12 are significantly lower per mouse: *Ptprd*, *Satb2*, *Cadm2*, *Nrg3*, *Ralyl*, *Dlg2* and *Dab1*. *Nrxn1* and *Mef2c*, both named in the text, are not (adjusted p = 0.14 and 0.15).

This also answers the composition question. Two of the three KO mice have fewer postmitotic cells (43%, 61% and 28% against 51%, 60% and 58% in WT), and postmitotic cells score highest. When every mouse is given the same proportions of the four states, the KO-WT gap in the 12-gene score narrows from −0.35 to −0.22 log2 CPM, and each KO mouse still scores below each WT mouse, though narrowly. So the different mix of cells explains part of the gap, and a lower score remains when the mix is held fixed. Within any single state, at most one of the 12 genes is significant.

**Do instead.**
- Reword the sentence and the legend of Fig. 2e so that the 12 genes are described as the most divergent among the high-loading genes of the module, and title S3j as a 12-gene mean, not as module activity.
- Show the per-mouse score before and after fixing the state mixture, beside Fig. 2e.
- Name only genes that pass the per-mouse test.
- Do not say "delay" on this evidence.

**Why it is better.** The claim then matches what was selected and tested, and the reader can see how much of the difference is the mix of cells and how much is expression.

**Suggested wording.** "Among the 50 highest-loading genes of the most genotype-divergent excitatory module, the 12 that diverged most between genotypes along pseudotime were predominantly lower in NM1 KO (Fig. 2e); seven were significantly lower in a per-mouse pseudobulk test, including *Ptprd*, *Cadm2*, *Dlg2*, *Satb2* and *Dab1*. An observed-count score for these 12 genes, which were selected in the same dataset, was lower in each KO mouse than in each WT mouse, and remained lower when every mouse was given the same proportions of states."

### 3. The excitatory "synaptic" state depends on the clustering seed

**The issue.** The four excitatory states of Fig. 2c reproduce exactly from your object with the recorded settings. With each of the four other random seeds I tried, at the same resolution, the cells labelled synaptogenic do not form their own cluster: about a third join the postmitotic cluster and two thirds a migrating cluster. The same happens when the neighbour graph is rebuilt and in three refits of the model.

The cells themselves are a recoverable group. *Slit3* and *Nrp1* are highest in them, and in each case there is a resolution between 0.15 and 0.3 at which one cluster holds 96 to 100% of them, although that resolution differs between fits and gives 5 to 10 clusters in total.

This matters little for the lineage-wide score in point 2. It matters for anything that says where along maturation the genotypes diverge, because the trajectory is drawn through this cluster and the state proportions and within-state comparisons depend on it.

**Do instead.** Either show that the four states hold across seeds at a resolution you choose, or describe the synaptogenic population as a marker-defined group and not as a stable cluster. Report the resolution, seed and software versions used for clustering.

**Why it is better.** A reviewer who re-runs the clustering with a different seed may otherwise get three neuronal states and conclude that the fourth is an artefact, when the population can be recovered.

### 4. Astrocytes: the panels need the fit behind the figure

**The issue.** The astrocyte object in the Drive folder carries clusters only, with no pseudotime and no imputed expression, so Fig. 2i-k cannot be regenerated from it. Its Decipher run is dated 10 December, whereas the two neuronal objects date from March. Three further things need clarifying.

- The text describes three astrocyte clusters (l. 250-253); the object and the configuration have four, the fourth labelled "Stressed" (902 cells).
- The Methods (l. 829-834) say the most divergent module was chosen, while `ANALYSIS_NOTES.md` says module 3 was chosen partly for biological coherence.
- The stored states are not regenerated exactly from the object's own graph and recorded settings, unlike the neuronal objects.

**What the check shows.** I refitted the model three times. Each time, the most divergent module along the progenitor-to-synaptogenic axis is lower in every KO mouse than in any WT mouse, and it contains 5 or 6 of the 12 genes in Fig. 2k, with *Nrg1*, *Csmd1*, *Nkain2* and *Cadm2* present every time. So a related neuron-contact programme does come back. The refits use the same cells and mice, so this shows that the result does not hinge on one model fit; it is not a replication. At the level of individual genes, only *Ftl1* (higher in KO) is significant per mouse, whether the whole lineage or the cells of that branch are tested; none of the nine genes the text names as reduced is. These tests compare expression level. Whether a gene's course along pseudotime differs can only be tested with the original trajectory.

**Do instead.** Send the fit behind the figure. If it shows the same pattern, state the result at module level and keep *Ftl1* as increased. Say how the fourth state was handled, and make the Methods match the notes on how module 3 was chosen.

**Why it is better.** The astrocyte paragraph then rests on something that survives refitting, and is not exposed on nine individual genes.

### 5. Counts per cell and pseudotime correlate differently across excitatory states

**The issue.** Pseudotime correlates with total counts per cell at −0.57 in excitatory cells and −0.50 in interneurons. A reviewer seeing that will ask whether sequencing depth, and not maturation, orders the cells. Decipher's count model scales expected expression by each cell's library size, but the fit has no mouse term, and library ko4, which appears to be your KO3, has the highest median depth in every lineage (1.7 to 2.5 times the others in excitatory cells). Microglia are included in every fit as a "negative control", but no reported result uses them.

**What the check shows.** I looked at whether the relationship persists within mice and within annotated states.

- Within each mouse, counts and pseudotime correlate negatively across the lineage (Spearman ρ from −0.59 to −0.34 in excitatory cells and −0.59 to −0.44 in interneurons). Differences between libraries alone cannot explain this pattern.
- Within each mouse's excitatory postmitotic cells, the correlation is near zero (ρ from −0.10 to +0.07). Within its synaptogenic cells, the correlation is negative in all six mice (ρ from −0.70 to −0.27). That warrants caution when interpreting the order of cells within the synaptogenic state, whose cluster assignment also depends on the seed (point 3).

Once the 12 genes are selected, the lineage-wide score for each mouse can be calculated from observed counts without using pseudotime. Selecting the genes used pseudotime, and the composition-adjusted score also depends on the state assignments. The interneuron module survives removing any one mouse, including ko4. Without ko4 the excitatory gap is −0.25 log2 CPM, and −0.21 after fixing the state mixture. Refitting without microglia gives the same pattern for interneurons and astrocytes.

**Do instead.**
- Describe the model accurately in the Methods: a count model scaled by each cell's library size, fitted without a mouse covariate.
- Show the counts–pseudotime correlations for each mouse, both across the lineage and within each state, in the supplement. The values are in `review/robustness_check/tables/depth_pseudotime_within_groups.csv`.
- Mark KO3 in every per-mouse plot.
- Phrase results as differences "along the inferred state order", and avoid statements about timing inside the synaptogenic state.
- Either use the microglia in an explicit control comparison or drop the "negative control" wording.

**Why it is better.** It answers, with your own data, the first question a reviewer will ask on seeing pseudotime track counts per cell.

### 6. Are WT and KO animals littermates?

**The issue.** Methods (l. 697-698) list WT as Jackson C57Bl/6 and do not mention littermates. The NMF step removes *Gm8797* and *AC149090.1* as "genotype-marker genes". These are the two most significant genes in every lineage, about 20-fold and 3-fold higher in KO. In my experience genes of this kind often mark colony or substrain differences, though I have not checked that for these two. If controls came from a separate colony, background and maternal effects are confounded with genotype in the scRNA-seq, proteomics and behaviour.

Separately, the notebook loads a fourth KO library (ko1, 14,605 cells) and drops it under the heading "Integration without KO1", with no reason recorded. The paper reports three KO mice.

**Do instead.** State the breeding scheme. If littermates were used, say so in the Methods. If not, say so, list the backcross generation, and temper the behavioural and in vivo claims accordingly. State in the Methods that a fourth KO library was sequenced and excluded, and why. Say what the two excluded genes are and why they are removed.

**Why it is better.** This is the first thing a mouse-genetics reviewer checks, and a clear answer protects every in vivo figure.

### 7. Figure 4: the neurite-length result depends on the test and on the unit

**The issue.** For Fig. 4c I reproduce Welch p = 0.0035, with means of 72.9 and 57.0 µm. The medians are 43.5 and 40.3 µm and a Mann-Whitney test gives p = 0.12, so the mean difference depends on the upper tail of a skewed distribution. All Figure 4 tests treat neurites or somata as replicates, and the source file carries no culture identifier, so a per-culture analysis cannot be done from it.

**Do instead.** Add culture ID to the source data. Analyse per culture (culture means, or a mixed model with culture as a random effect) and show culture means over the individual points. Log-transform neurite length. For MitoTracker, add or cite a depolarisation control (FCCP) or a live TMRM measurement, since the probe was read after fixation.

**Why it is better.** If the MitoTracker effect holds per culture, it becomes much harder to dispute. If neurite length does not, the DIV3/DIV5 time course can carry the morphology claim instead.

### 8. Figure 5: the data show a genotype effect on locomotion, not a male-specific one

**The issue.** Total distance showed a genotype effect (p = 0.040). The genotype-by-sex interaction (p = 0.19) gives insufficient evidence that the effect differs between males and females. Centre entries and centre distance have no genotype main effect (p = 0.11 and 0.45).

**Do instead.** Report "reduced locomotion in KO mice, numerically larger in males" and drop "the principal behavioural phenotype of male NM1 KO mice" (l. 438-439). If a second cohort or another locomotor measure exists, add it.

**Why it is better.** The claim then matches the test, and a reviewer has nothing to remove.

### 9. Figure 3: proteins are discussed individually but tested only as a pattern

**The issue.** With three samples per genotype and thousands of proteins, PLS-DA is expected to separate the groups whatever the data, and VIP > 1 is a ranking, not a significance threshold. No per-protein test is reported, most highlighted changes are small on the colour scale, and no multiple-testing correction is stated for the phosphosites.

**Do instead.** Run limma (or an equivalent moderated test) per protein and per phosphosite with FDR, normalise phosphosites to protein abundance in the model, and mark which named proteins pass. Keep the PLS-DA as an overview only.

**Why it is better.** The OXPHOS and presynaptic conclusions then rest on named, tested proteins.

### 10. The mitochondrial story needs one consistent statement

**The issue.** The text speaks of "repression" of mitochondrial programmes, but in P0 excitatory neurons OXPHOS transcripts are increased while the proteins are reduced, and the whole-brain upstream-regulator analysis predicts NFE2L2 and ESRRG activation.

The single-cell data point the same way at mouse level. In all three lineages most significant changes are increases in KO, and 55 to 60 of the 76 ribosomal-protein genes tested are significantly higher, as are OXPHOS and mitochondrial genes such as *Atp5g2*, *Ndufb8* and *Uqcc3*. A uniform rise in ribosomal transcripts can also come from ambient RNA or library quality, so this is worth one check against the P0 whole-brain bulk RNA-seq before it is used. It is optional, and not needed to revise Figure 2.

**Do instead.** State it as found: promoter accessibility and expression fall in MEFs; in cortex, protein falls while mRNA rises. Offer post-transcriptional loss with transcriptional compensation as the hypothesis, and name the experiment that would test it (complex assembly or turnover).

**Why it is better.** The discrepancy becomes a finding with a next step instead of an inconsistency.

### 11. Figure 6 shows membership, not enrichment

**The issue.** Fig. 6c shows eleven of the 224 Community 114 genes as changed in mouse, with no test of whether that exceeds expectation. A *MYO1C* eQTL also covers all isoforms, not NM1 specifically.

**Do instead.** Test the overlap against the set of expressed orthologues (hypergeometric or permutation) and report it whatever the outcome. Say explicitly that the human data concern the gene, not the isoform.

**Why it is better.** It either gives the figure a result or lets it be presented honestly as context.

### 12. Title and framing

"Couples" and "chromatin-level coordinator" assert a mechanism in neurons. The chromatin data are from fibroblasts and the neuronal data are associations. "NM1 loss alters..." or "NM1 is required for..." is defensible with the current evidence; "couples" would need chromatin data from neurons or a rescue.

## Repository and Methods

- **Citation.** The code uses `scdecipher` 0.1.2 (Nazaret et al., bioRxiv 2023, Azizi lab). Reference 47 is a different tool with the same name (Xia, Cao & Gao, spatial omics). Replace it.
- **The analysis script stopped with an error as committed.** `scripts/02_run_manuscript_analysis.py` passed `legacy_binning` to `module_condition_difference`, which does not take that argument. I fixed this on the review branch (commit `8429692`). I could not run the two pipeline scripts end to end, because the integrated object and the trained models are not in the Drive folder. Once they are, run all three lineages and commit the `results/` tables that are source data for Figure 2.
- **The 25% expression filter removes no genes.** It is applied to imputed values, which are never zero, and I confirmed that it removes none in either neuronal lineage. Either apply the filter to observed counts or remove the sentence at l. 815-816. The filter is also switched off, and one extra gene excluded, for the astrocyte synaptogenic branch; make the branches consistent or explain why.
- **Module selection.** Describe the rule as implemented: the largest absolute difference in mean activity, in either direction. The rule depends on how each module is scaled: with a different NMF initialisation the same interneuron module is found but ranks third. Ranking on the standardised difference of per-mouse mean activity would remove that dependence. Give a reason for the number of components per lineage (5, 8, 6).
- **Gene ranking.** Describe it as implemented: the 50 highest-loading genes, re-ranked by the area between the WT and KO curves over 25 equal-width pseudotime bins. In the excitatory lineage 26% of cells sit at the maximum pseudotime and fall outside the last bin; the gene list is the same when they are included, but the Methods should say which was done.
- **Supp. Fig. S3j-l.** The repository has no code for the per-replicate curves of the 12-gene mean z-score that this legend describes; its module plot draws one median per genotype. Add the code, and say in the legend which values are plotted.
- **GO panels.** The terms named in the text for Fig. 2d and 2g are returned by the script. They come from 30 of the module's high-loading genes against the variable-gene background, so they describe what the module is, not what NM1 loss does; say so in the Results.
- **Clustering.** Give the Leiden resolution, seed and software versions per lineage. The text says 0.1 throughout; the configuration and the astrocyte object use 0.15.
- **Fig. 2b.** A Wilcoxon test on three against three cannot go below p = 0.1. Report the per-mouse fractions and say the design cannot detect modest shifts, instead of "did not differ significantly".
- **Trajectory wording.** Pseudotime here is position along a hand-ordered path between clusters at a single age. "Along the inferred state order" is accurate; "maturation rate" is not.
- **Environment.** The README calls the environment reconstructed. Export the original `vf_env3` lock and commit it.

## Minor

- Reference 14 is a graphene-film paper cited for ADHD.
- References 17 and 18 are narrow studies cited for a general statement on Alzheimer's and Parkinson's disease; use reviews.
- Reference 7 has no authors.
- Line 253 cites "33,34" for *Sparcl1* and *Ptn*; the reference list has these as 39 and 40.
- Data availability still contains `[GSEXXXXX3]` and `[PXD…]`.
- Supp. Fig. S4a-c: "n = 7 WT and 6 KO cells" appears to mean fields or cultures; clarify.
- Supp. Fig. S2c and S4h-p: state what n = 10 and n = 15 are (images, fields, cultures).
- If length becomes a concern, Figure 6 and the metabolite panel (Fig. 1l) contribute least to the argument.

## What I need from you

1. The astrocyte fit behind Fig. 2i-k, with pseudotime and imputed expression. This decides the wording of the astrocyte paragraph (point 4).
2. The breeding scheme for WT and KO animals, and the reason ko1 was excluded (point 6).
3. What *Gm8797* and *AC149090.1* are, and why they are removed before NMF.
4. The sample key: which library is KO3.
5. The integrated object and the trained Decipher models for the three lineages, so that the pipeline can be run from start to finish and the Figure 2 source tables committed.
6. The Figure 4 source file with a culture ID column.
7. If you want to use the ribosomal-protein result, the P0 whole-brain DESeq2 table.

Items 1 and 2 decide wording in the paper; the others are for the Methods and source data. The per-mouse tables and figures in `review/robustness_check/` can serve as drafts for the Figure 2 supplement.
