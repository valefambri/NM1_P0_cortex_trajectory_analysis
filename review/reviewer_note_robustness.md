# Reviewer note: robustness of the single-cell trajectory results (Fig. 2, Supplementary Fig. 3g–l)

11 December 2026. Companion files: [claims ledger](claims_ledger_robustness.md), [tables, figures, scripts and logs](robustness_check/).

## Summary

Figure 2 asks whether cortical neurons and astrocytes lacking NM1 express their maturation programmes differently at P0. I re-ran the trajectory analysis from the three objects in the Drive folder, read the repository code and the notebook in full, and generated the stability checks that the manuscript does not yet contain. The answer differs by lineage.

- **Interneurons: the result holds up.** A group of adhesion, axon-guidance and synaptic genes is lower in every KO mouse. A related programme is recovered across NMF ranks, and 27 of its 50 highest-loading genes are significantly lower at mouse level. Omitting each mouse in turn leaves the genotype contrast ranked first on the fixed six-mouse fit. Which 12 genes head the list depends on the model fit.
- **Excitatory neurons: 11 of the 12 genes shown are lower in KO, but the module they are attributed to is not.** The selected module is on average *higher* in KO and is unstable to several analysis choices. The supported statement is about a set of selected genes, seven of which pass a mouse-level test.
- **Excitatory states: the synaptogenic state depends on the clustering seed.** The four states of Fig. 2c reproduce exactly from the stored object. With each of the four other random seeds I tried, the cells labelled synaptogenic do not form their own cluster.
- **Astrocytes: the programme returns on refitting, the individual genes do not pass a mouse-level test.** The shared object carries no trajectory, so I refitted it three times. Each time a module of neuron-contact genes is lower in all three KO mice than in any WT mouse and contains 5 or 6 of the 12 genes in Fig. 2k. Only *Ftl1* is significant at mouse level, in the whole lineage and along either branch.
- **Two findings that are not in the manuscript.** Interneuron progenitors make up a larger share of the lineage in every KO mouse. And in all three lineages most significant mouse-level changes are *increases* in KO, with ribosomal-protein genes strongly over-represented among them and several mitochondrial genes included; this bears on the mitochondrial result in Fig. 3g.

All mouse-level statements are three against three. Complete separation of the two groups has an exact rank-test p of 0.1, so separation is reported as a description, and significance comes only from the pseudobulk DESeq2 tests. The figure genes were chosen for differing between genotypes in these same cells, so those tests confirm the direction at mouse level; they are not an independent replication.

## What was checked in the code

| Item | Read | Executed | Outcome |
|---|---|---|---|
| Repository `src/`, `scripts/`, `config/`, notes | In full | Unit tests: 4 of 4 pass. NMF, module ranking, gene ranking, scoring, composition and plotting functions run on the Drive objects. GO script run unmodified. | The functions give the Fig. 2e and 2h gene lists. One call in `02_run_manuscript_analysis.py` passes an argument to a function that does not accept it, which by the function's signature raises an error; fixed in a separate commit on this branch (8429692); the script was not run end to end. |
| Decipher fitting | In full | Refitted with the same call and default settings as `fit_decipher` (CPU, scdecipher 0.1.3): ten runs, three excitatory, four interneuron and three astrocyte, one per lineage without microglia | See per-lineage sections |
| Clustering into states | In full | Re-run on the neighbour graph stored in each object, with the recorded settings and with four other random seeds | Excitatory and interneuron states are regenerated exactly with the recorded seed. The astrocyte states are not (see astrocyte section). |
| `01_fit_decipher.py`, `02_run_manuscript_analysis.py` end to end | In full | Not run: the integrated input object and the trained model weights are not in the Drive folder | Cannot confirm the scripts regenerate the stored objects |
| Notebook (220 cells) | In full | Not run: its inputs are not in the Drive folder | Covers merging, integration, annotation, cell-type proportions and pseudobulk DESeq2. **It contains no Decipher or NMF code**, so there is no record of how the stored trajectory objects were made other than the repository. |

Two things from the notebook affect Figure 2. A fourth KO library (ko1, 14,605 cells) is loaded and then dropped under the heading "Integration without KO1", with no reason recorded. And library ko4, which appears to be the manuscript's KO3, has the highest median counts per cell in all three lineages: 1.7 to 2.5 times each of the other five in excitatory cells, 1.4 to 1.8 times in interneurons and 1.1 to 1.8 times in astrocytes.

One earlier concern is withdrawn. Comments in the notebook describe some microglia sub-clusters as neuronal contamination. In the objects actually used, the 584 cells labelled microglia are the same cells in all three lineages, 98.6% of them express at least two of six microglia markers, and at least 577 of them sit in a cluster of their own in each object.

## Which results were validated

"Reproduced" means the stored object and the repository code give the published panel. "Stable" means the result survives the perturbations listed.

| Panel | What the manuscript reports | Check generated | Outcome | Add to |
|---|---|---|---|---|
| S3g–i | Marker genes define the trajectory states | Marker expression per state and per mouse | Supported: 23 of 24 named markers are highest in the state they define (*Nrg1* is marginally higher in a fourth astrocyte state) | Clarify that marker identity alone does not establish developmental order |
| 2c | Four excitatory states | Clustering re-run on the stored graph with five seeds; graph rebuilt; refit ×3; resolution sweep | Reproduced exactly with the recorded seed. **Not stable**: with four other seeds, a rebuilt graph or a refitted model, the synaptogenic state does not separate at the configured resolution. At one resolution per fit, between 0.15 and 0.3, one cluster holds 96–100% of its cells | Results (qualify), Supplementary, Methods |
| 2d | GO terms of the excitatory module | GO script on reproduced top 30 | Reproduced: all four term families in the text are returned. The strongest terms are transcriptional repression; "postsynaptic density organization" rests on three genes | Legend: specify the 30 genes selected by divergence |
| 2e | "Most top-weighted genes" of the module reduced in KO | Reproduction; NMF settings; leave-one-mouse-out; binning; label shuffling; mouse-level DESeq2 | Reproduced 12 of 12. **Not stable** as a module result. 7 of 12 genes significant at mouse level | Results (reword), Supplementary, Methods |
| S3j | "Module 6 activity" along pseudotime | Per-mouse observed-count score | The curve is the mean of the 12 selected genes, not the module's activity, which is higher in KO | Legend |
| 2f | Three interneuron states | Clustering with five seeds; refit ×4 | Reproduced exactly with the recorded seed. Progenitor state stable to seed (the postmitotic state splits in two with three of four other seeds). After refitting, 94–97% of cells keep their state once clusters are matched to the stored ones; pseudotime rank correlation 0.93–0.96 | Supplementary |
| 2g | GO terms of the interneuron module | GO script | Reproduced | Legend: specify the 30 genes selected by divergence |
| 2h | "All top-weighted genes" of the module reduced in KO | As 2e, plus Decipher refits | Reproduced 12 of 12. Recovered across component numbers. Its contrast remains first when any one mouse is omitted on the fixed fit; the automatic pick changes with the initialisation and with 1,000 variable genes. 6 of 12 significant at mouse level, 27 of 50 for the module. Exact gene list depends on the Decipher fit (5–7 of 12 after refitting) | Results, Supplementary, Methods |
| S3k | Module 5 activity along pseudotime | Per-mouse observed-count score | Supported: all three KO below all three WT, in the lineage and in two of three states | Supplementary |
| 2i | Astrocyte states | Clustering on the stored graph; refit ×3 | Stored states not regenerated exactly from the stored graph (6 clusters against 5). After refitting, 87–93% of cells keep their state. Fig. 2i labels the fourth state, Stressed; Results and S3i describe three | Methods |
| 2k, S3l | Astrocyte module genes reduced in KO | Refit ×3 with the full downstream chain; observed counts and DESeq2 (whole lineage, per state and per branch) for the Fig. 2k genes | The stored object cannot regenerate the panels. In each refit the most divergent module is lower in KO, separates the mice and contains 5–6 of the 12 genes. In raw counts the direction holds for 9–10 of the 10 reduced genes and for *Mt1*, *Ftl1*; only *Ftl1* is significant, in the whole lineage and along either branch | Results (reword to module level), Supplementary |
| 2j | GO terms of the astrocyte module | Not run on the refit gene lists | Not validated | — |
| — | Not reported | State composition per mouse | Interneuron progenitors higher in every KO mouse, in the stored clustering, with four other clustering seeds and in four refits | Results |
| — | Not reported | Lineage pseudobulk DESeq2 | Most significant genes are higher in KO in all three lineages; 55–60 of 76 ribosomal-protein genes among them | Results, after one check |
| 2a, 2b, S3b–f, Fig. 3d–g mRNA columns | UMAP, cell-type proportions, QC, pseudobulk by cell type | Not re-run: inputs not shared | Not validated | — |

## Interneurons: the adhesion and synaptic programme is lower in every KO mouse

The module behind Fig. 2h is recovered at every number of components from 4 to 12, is lower in KO each time, and separates the three KO from the three WT mice each time. It is the most divergent module with 4 to 10 components and the second with 11 or 12. Between 7 and 12 of the 12 figure genes come back, 10 or more from six components upward. For the omission check, Decipher and NMF were fitted once to all six mice. Recalculating the contrasts and gene ranking with each mouse omitted kept the interneuron module first and retained 9 to 12 figure genes. A five-mouse refit would answer a different question about module discovery. Among the ten ways of dividing six mice into two groups of three, the true genotype division gives the largest difference, whether the module is fixed or chosen afresh for each division.

In the raw counts, 47 of the module's 50 highest-loaded genes are lower in KO, so the 12 shown are representative. In a DESeq2 test on per-mouse pseudobulk, 46 of 50 have a negative fold change and 27 are significant (adjusted p < 0.05), all lower in KO. Of the 12 in the figure, six are significant: *Lsamp*, *Foxp2*, *Ctnna2*, *Robo1*, *Dlg2* and *Kcnd2*. Giving each mouse the same state mixture narrows the KO–WT gap on the plotted standardized 12-gene score from −1.381 to −0.948 (69% retained). Each KO mouse still scores below every WT mouse. The separate weighted mean of state-level log2 expression retains 73% (−0.51 to −0.37 log2 CPM).

Two qualifications belong beside the figure.

- ***Dcc* should not be a named example.** It ranks first in Fig. 2h, but its mouse-level log2 fold change is −0.05 (p = 0.73); only one KO mouse falls below the WT range. Across the 50 genes, the size of the imputed difference plotted in the figure correlates only weakly with the difference in the raw counts (rank correlation 0.33), so bar length in Fig. 2h is not a guide to effect size.
- **The exact list depends on the Decipher fit.** Refitting the model four times (three seeds, and once without the microglia) returns the stored state for 94–97% of cells once clusters are matched, and the same cell ordering (rank correlation 0.93–0.96), but the automatic "most divergent module" then shares only 1 or 2 of the 12 genes. In two of the four refits it is a module that is higher in KO, whose leading genes include *mt-Co2*, *Dbi* and *Fabp7*. The module that best matches the figure genes (5 to 7 of 12; it is identified by that overlap) is lower in KO and separates the mice in all four. The programme persists across refits; its membership is not fixed to these 12.

The pick also depends on a setting that is easy to overlook: with a slightly different initialisation of the factorisation the same module is found but ranks third, and with 1,000 instead of 2,000 variable genes only 3 of 12 genes return.

## Interneuron progenitors are a larger share of the lineage in every KO mouse

Progenitors make up 26.5%, 26.5% and 30.3% of the interneuron lineage in the KO mice against 15.7%, 17.1% and 22.6% in WT. The three KO mice stay above the three WT mice in all four refits and with each of four other clustering seeds. The refits and seeds re-cluster the same cells from the same mice, so they show that the result does not depend on one clustering; they are not further replicates. Nearly all cells in the progenitor state are annotated interneuron progenitors (2,182 of 2,198; a further 328 annotated progenitors fall in the migrating state), so the observation is related to the cell-type proportions of Fig. 2b, which I could not re-run. It gives the interneuron section an observation that does not rely on gene selection or imputation. Because it is a ratio of two populations at one age, it supports "a shift towards the progenitor state" and not a rate of maturation, and it would be sensitive to how much ganglionic eminence each dissection included.

## Excitatory neurons: 11 of the 12 selected genes are lower in KO and the module’s average activity is higher

The 12 genes in Fig. 2e reproduce exactly, and at mouse level 11 have a negative fold change and seven are significant: *Ptprd*, *Satb2*, *Cadm2*, *Nrg3*, *Ralyl*, *Dlg2* and *Dab1*. *Nrxn1* and *Mef2c*, both named in the text, are not (adjusted p = 0.14 and 0.15). On the plotted standardized 12-gene score, the excitatory KO–WT gap narrows from −1.344 to −0.937 at a common state mixture (70% retained). Each KO mouse still scores below each WT mouse. The earlier weighted mean of state-level log2 expression retains 62% (−0.35 to −0.22 log2 CPM). Both are descriptive comparisons for these six mice and their annotated states.

For the plotted-score calculation, reconstruct gene counts and library sizes per cell within mouse and state. Reweight both to the mean of the six mouse-specific state fractions, pool, and calculate log2(CPM + 1). Standardize each gene with the original six lineage profiles’ mean and sample SD before averaging the 12 genes. At the original mixtures this reproduces all saved mouse scores within 0.000002 standardized units. [Calculation](robustness_check/scripts/verify_mixture.py) · [Per-mouse scores](robustness_check/tables/mixture_scores.csv)

The manuscript's sentence is careful on one point: it says that "most top-weighted genes were reduced", not that the module is reduced. Two things still need correcting. The 12 genes are not the top-weighted ones: they are the 12 of the module's 50 highest-loaded genes whose WT and KO curves diverge most. And although they do belong to the module, their direction does not describe it, so Fig. 2e and S3j cannot stand for the module, for four reasons.

- **Direction.** Module 6 is the most divergent module, but its activity is higher in KO, and the per-mouse values overlap. Of its 50 highest-loaded genes, 22 are lower in KO in the raw counts; in DESeq2, 12 are significantly higher and 7 significantly lower. The 12 shown were ranked by the size of the KO–WT difference along pseudotime, which picked out the minority that go down.
- **Dependence on the number of components.** Across the range tested (4 to 12), the module exists only with seven or more components. It is the most divergent at 8 to 12 and third at 7.
- **Dependence on individual mice.** Omitting one mouse from the contrast on the fixed representation changes which module is selected in three of six cases, and 5 to 7 of the 12 genes then return.
- **Selection can produce the effect.** When the whole procedure is repeated with mice assigned to arbitrary groups, one shuffled grouping gives a larger difference (0.41 log2 CPM) than the true genotypes (0.33).

The earlier equal-count sensitivity check split identical pseudotimes by row order. Five excitatory and six interneuron bins contained only one genotype. This made all 50 divergence scores undefined in each lineage, so the reported overlaps of 3/12 and 8/12 are withdrawn. In the original equal-width analysis both published lists reproduced in order. When ties were kept together, the 25 requested quantiles yielded 19 excitatory and 17 interneuron intervals, each containing both genotypes. Equal interval weights retained 11/12 excitatory and 10/12 interneuron genes. Weighting by interval width to approximate area retained all 12 in both lineages. These results support stability of membership to binning on the fitted representation. [Verification script](robustness_check/scripts/verify_binning.py) · [Occupancies and gene lists](robustness_check/logs/binning_results.txt)

To reproduce the two checks from the repository root, run `python review/robustness_check/scripts/verify_mixture.py .` on the committed profiles. In the Decipher environment, run `python review/robustness_check/scripts/verify_binning.py ANALYSIS_DIRECTORY` where `ANALYSIS_DIRECTORY` contains the original `drive_download/` checkpoints and `nm1_check/` top-50 ranking files. The original R5 lines in `robust.log` document the superseded run; use `binning_results.txt` and the corrected binning tables for reporting.

Within individual states, none of the 12 genes is significant in migrating, postmitotic or progenitor cells, and one (*Frmd4b*) is in the synaptogenic state; the direction is negative for 9 to 11 of 12 in each. The difference is therefore detectable at mouse level for the lineage as a whole but for at most one gene within any single state, whereas "along the trajectory" implies a stage.

## The excitatory synaptogenic state depends on the clustering seed

Fig. 2c shows four excitatory states. Running the configured clustering on the neighbour graph stored in the object returns exactly those states, so the states in the figure follow from the stored object and the configured settings. Of the five seeds I tried, only the recorded one does so. With each of the four others, on the same graph and at the same resolution, the 3,770 cells labelled synaptogenic do not form their own cluster: about a third join the postmitotic cluster and two thirds a migrating cluster. With three of those seeds the progenitors also share a cluster with 2,700 or more migrating cells. The same division of the synaptogenic cells appears when the graph is rebuilt from the stored latent space and in all three Decipher refits.

The named markers support the state label. Independent evidence would be needed to establish its position relative to the postmitotic group or exclude a subtype difference. Their two named markers, *Slit3* and *Nrp1*, are highest in them, and in the stored graph, the rebuilt graph and each refit there is a resolution between 0.15 and 0.3 at which one cluster contains 96 to 100% of them. That resolution differs between fits, and the cluster then comes with 5 to 10 clusters in total, not four states. So the population is recoverable from the data, while the four-state partition at resolution 0.1 was obtained with one seed of the five tried.

Three excitatory results inherit this: the state proportions, the within-state tests, and pseudotime, because the configured trajectory is drawn through the synaptogenic cluster. I could not measure how much the Fig. 2e ranking changes when that cluster is absent, since the refits without it had no trajectory fitted. Once the genes are fixed, their observed-count lineage scores can be computed without the within-lineage state labels.

The interneuron states were tested the same way and behave differently. With the four other seeds the progenitor cluster keeps 2,079 to 2,191 of its 2,198 cells and the progenitor share separates the genotypes each time; the postmitotic state splits in two with three of the seeds.

## Astrocytes: a neuron-contact programme lower in KO returns on refitting, but the individual genes do not pass a mouse-level test

The astrocyte object in the Drive folder carries clusters only: no pseudotime, no imputed expression and no model, so Fig. 2i–k and S3l cannot be regenerated from it directly. Its Decipher run is dated 10 December, the day it was shared, whereas the two neuronal objects date from March. Whether it is the fit behind the submitted figure is not recorded.

I therefore refitted the model three times (two seeds, and once without the microglia) and ran the repository's downstream steps on each. Between 87% and 93% of cells return to their stored state. Along the progenitor-to-synaptogenic axis the most divergent module is lower in KO in every refit and separates the three KO from the three WT mice each time. Its 12 leading genes include 6, 6 and 5 of the 12 in Fig. 2k: *Nrg1*, *Csmd1*, *Nkain2* and *Cadm2* in all three refits, *Ctnna2* in two, and *Nlgn1*, *Grik2* and *Adgrb3* in one each. *Zbtb20*, *Robo2*, *Mt1* and *Ftl1* do not appear. On the progenitor-to-homeostatic axis the most divergent module is likewise lower in KO and separates the mice in every refit. The three refits use the same cells and mice, so they show that the result does not depend on one model fit; they are not independent confirmations, and I did not run the label-shuffling comparison for astrocytes.

At the level of single genes the support is weaker. In the raw counts, 9 of the 10 genes shown as reduced in Fig. 2k are lower in KO along the synaptogenic branch (*Robo2* is unchanged) and 10 of 10 along the homeostatic branch; *Mt1* and *Ftl1* are higher in both. Individual mice overlap for most genes: the groups separate completely for 5 of 12 genes on one branch and 6 of 12 on the other. In the whole-lineage mouse-level test only *Ftl1* is significant (adjusted p = 0.005, higher in KO); *Nkain2* is at 0.07 and the other ten between 0.19 and 0.94. State proportions show no consistent shift.

The figure describes the progenitor-to-synaptogenic axis, so I also tested the cells of that branch alone, pooled per mouse. The answer is the same: *Ftl1* is significant (adjusted p = 0.024) and none of the ten reduced genes is (*Nkain2* 0.14, *Ctnna2* 0.21, the rest 0.37 to 0.76). Within single states only *Ctnna2* reaches significance among them (homeostatic cells, 0.046). These tests compare expression level between genotypes; they do not test whether a gene's course along pseudotime differs, which cannot be done without the trajectory behind the figure.

The supported statement is therefore at module level: a programme of neuron-contact genes has lower activity in KO astrocytes. Of the nine genes the text names as reduced, eight have a negative fold change on the synaptogenic branch (*Robo2* is positive, +0.20 log2, adjusted p = 0.48), and none passes a mouse-level test on the lineage or on the branch.

Two points about the object need clarifying before the panels are final.

- **The stored states do not follow exactly from the stored graph.** Clustering with the recorded settings gives six clusters against the five stored, with about 5% of cells assigned differently. The neuronal objects are regenerated exactly in the same environment. This would be explained by a different software environment for the December fit or by labels changed after clustering; the files do not say which.
- **The text describes three astrocyte clusters; the object has four.** The fourth, labelled "Stressed" in the configuration (902 cells), is labelled in Fig. 2i, omitted from the Results and S3i marker panel, and lost in one of the three refits. State which cells entered each branch.

## In all three lineages most mouse-level changes are increases, with ribosomal-protein genes strongly over-represented

The trajectory analysis looks for genes that differ along pseudotime and reports those that go down. A plain per-mouse comparison of each lineage shows that most significant genes go the other way: 760 higher against 350 lower in excitatory cells, 446 against 230 in interneurons, and 319 against 32 in astrocytes. Of the 76 cytoplasmic ribosomal-protein genes tested, 57, 60 and 55 are significantly higher in KO and none is lower, a strong over-representation among the up-regulated genes (Fisher's exact test, p < 1e-47 in each lineage). The typical increase is about 35% (median log2 fold change 0.42 to 0.44). The mitochondrial and OXPHOS genes *Atp5g2*, *Uqcc3*, *Cox7a2l*, *Ndufb8*, *Timm13* and *Mrpl54* are significantly higher in all three lineages; I did not test mitochondrial genes as a set.

This matters for the argument of the paper. The manuscript already reports higher ribosomal-protein transcripts in KO iNeurons (S2g) and mentions higher OXPHOS transcripts in the cortex as a contrast to the lower protein levels in Fig. 3g. The single-cell data show the same increase at mouse level in all three lineages, and Figure 2 does not show it. One check should come first: a uniform increase in ribosomal transcripts across unrelated cell types can also come from ambient RNA or library quality. The P0 whole-brain bulk RNA-seq (S3m–n) is independent of single-cell library preparation; if ribosomal-protein genes are higher there too, a single-cell artefact becomes unlikely.

The two most significant genes in every lineage are *Gm8797* (about 20-fold higher in KO) and *AC149090.1* (about 3-fold). These are the two genes the configuration file removes before NMF. The Methods do not mention the exclusion or the reason.

## Counts per cell and pseudotime correlate differently across excitatory states

Pseudotime correlates with counts per cell at −0.57 in excitatory cells and −0.50 in interneurons, at −0.48 to −0.55 in the four interneuron refits, and at −0.39 to −0.48 along the astrocyte synaptogenic axis in its refits. Decipher's count model scales expected expression by each cell's library size, and the encoder that places cells receives log-transformed raw counts; the fit has no mouse covariate.

Across each lineage, the correlation is negative within every mouse (excitatory ρ from −0.59 to −0.34, interneuron ρ from −0.59 to −0.44). Differences between libraries alone cannot explain this pattern. Median counts are higher in progenitors than in postmitotic cells in both lineages (6,193 versus 1,967 in excitatory cells and 6,782 versus 2,326 in interneurons). Within each mouse, excitatory postmitotic cells show little correlation (ρ from −0.10 to +0.07), while synaptogenic cells show a negative correlation in all six mice (ρ from −0.70 to −0.27). The latter observation and the sensitivity of that cluster to the seed both warrant caution when interpreting cell order within it.

The observed-count lineage score can be computed for each mouse without pseudotime once the 12 genes are fixed. Their selection used pseudotime, and the fixed-mixture comparison also uses the inferred state assignments. I did not decompose the correlation in the astrocyte refits.

S3f already reports per-mouse broad cell-type fractions. Cite it alongside Fig. 2b and report percentage-point differences. S3j–l show replicate curves. The additional panels report observed counts per mouse and the common-mixture scores. The genotype contrasts in Fig. 2e/h/k summarise median differences across bins and do not by themselves test a genotype-by-pseudotime interaction. GO in Fig. 2d/g/j describes the 30 most divergent genes among the 50 highest-loading candidates against the tested variable-gene background.

## What to add, and where

**Results**

1. For Fig. 2e and 2h, report the mouse-level test beside the trajectory result: how many of the 12 genes, and of the 50 module genes, are significant per lineage. Name as examples only genes that pass it.
2. Reword the excitatory sentence and the Fig. 2e and S3j legends. "Most top-weighted genes were reduced" is already limited to a subset; what needs changing is "top-weighted", and the legends' implication that the 12 genes stand for the module. Suggested: "Among the genes loading on the most genotype-divergent module, those diverging most along pseudotime were predominantly lower in NM1 KO (Fig. 2e); 7 of 12 were significantly lower in a per-mouse pseudobulk test." Show the per-mouse score before and after fixing the state mixture beside it.
3. Add the interneuron progenitor proportion as a sentence with a per-mouse panel.
4. Optionally, and not as a condition for revising Figure 2, add the ribosomal-protein up-regulation across lineages, and the mitochondrial genes if a set-level test supports them, if the bulk RNA-seq check supports it, and link it to Fig. 3g.
5. If the fit behind the figure shows the same, reword the astrocyte sentence to the module level, for example: "a module of neuron-contact genes, including *Nrg1*, *Csmd1*, *Nkain2* and *Cadm2*, had lower activity in NM1 KO astrocytes along the progenitor-to-synaptogenic axis". Keep *Ftl1* as increased; it is the one gene that passes the mouse-level test.
6. Qualify the excitatory states. Either show that the four states hold across clustering seeds at a chosen resolution, or describe the synaptogenic population as a marker-defined group (*Slit3*, *Nrp1*) and not as a stable cluster.

**Supplementary**

1. Per-mouse observed-count scores and state composition for each lineage. The repository already produces these plots; the six I generated are in [robustness_check/figures](robustness_check/figures/).
2. A stability table per lineage: number of components, number of variable genes, mouse omission on fixed factors, and tie-preserving binning. Source tables: `*_nmf_stability.csv`, `*_leave_one_mouse_out.csv`, `*_binning.csv`.
3. The label-shuffling comparison (`*_selection_null.csv`).
4. Decipher refit stability: state agreement, pseudotime correlation, gene-list overlap (`refit/*/summary.json`).
5. Lineage and per-state pseudobulk DESeq2 tables (`deseq_*.csv`), with the figure genes flagged.
6. Pseudotime against counts per cell, within mice and within states (`depth_pseudotime_within_groups.csv`), and the fraction of cells at the pseudotime maximum.
7. State stability across clustering seeds and resolutions (`leiden_on_stored_graph.csv`, `leiden_resolution_sweep.csv`).

**Methods**

1. Cite Decipher correctly (Nazaret et al.; reference 47 is a different method of the same name) and give the package version, device and seed. State that its count model is scaled by each cell's library size and that no mouse covariate was used.
2. Give the Leiden resolution, random seed and software versions (scanpy, leidenalg, igraph) per lineage. The text says 0.1 throughout; the configuration and the stored astrocyte object use 0.15. The seed matters: of five tried, only the recorded one gives the excitatory synaptogenic state.
3. State the number of astrocyte states as it is in the object (four, plus microglia) and how the fourth was handled.
4. State the module selection rule as it is implemented: largest absolute difference in mean activity, in either direction, with the module index then fixed.
5. Describe the gene ranking as it is implemented: the 50 highest-loaded genes, re-ranked by the area between the KO and WT curves over 25 equal-width pseudotime bins. "Top-weighted genes" in the legends is not accurate. State that cells at the maximum pseudotime fall outside the last bin (26% of excitatory cells), or change the binning; the gene list is the same either way.
6. Remove or correct "filtered to retain genes expressed in at least 25% of cells". The filter is applied to imputed values, which are never zero, and removes no gene in either neuronal lineage.
7. State which genes are excluded before NMF (*Gm8797*, *AC149090.1*; also *Gm29260* on one astrocyte branch) and why.
8. State that a fourth KO library was sequenced and excluded, and why.
9. Either show a comparison that uses the microglia or remove the description of them as a negative control. They are fitted with each lineage and then excluded; no reported result uses them.
10. Add the methods for whatever is taken from this note: observed-count scoring, per-state pseudobulk tests, stability analyses.
11. Deposit the integrated object and the trained Decipher models with the code. Without them the pipeline cannot be run from start to finish.

## Not validated

- Fig. 2a, 2b and S3b–f: the integrated object is not in the Drive folder.
- Fig. 2i–k as plotted. The astrocyte results above come from refits, not from the fit behind the figure, and GO (Fig. 2j) was not run on the refit gene lists.
- How the excitatory gene ranking changes when the synaptogenic cluster is absent.
- The pseudobulk mRNA columns of Fig. 3d–g. My lineage-level DESeq2 pools each neuronal type with its progenitors and uses different filters, so it is related to those columns but does not reproduce them.
- The plotted values of the GO panels; I compared the returned terms with the manuscript text.
- Everything outside the single-cell analysis.

## Decision

The interneuron result can be used now, with the mouse-level counts and the progenitor proportion added. The excitatory result should be reworded from a module to a gene set before submission, and the four-state description either shown to hold across clustering seeds or qualified. The astrocyte result can be stated at module level once the fit behind the figure is confirmed; the gene-level sentence should go.

To close the open items I need: the integrated object and the Decipher models for all three lineages; confirmation of which astrocyte fit is in the figure, given that the shared one is dated 10 December; the reason ko1 was dropped; the reason *Gm8797* and *AC149090.1* are excluded; and the P0 whole-brain DESeq2 table, to check the ribosomal-protein genes.
