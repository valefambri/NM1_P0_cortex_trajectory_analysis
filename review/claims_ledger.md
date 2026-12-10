# Claims ledger for `comments_for_Valentina.md`

Status key: **R** = source re-read while drafting; **C** = computed here; **P** = read off a plot by eye; **M** = from memory or general knowledge, not checked against a source.

| # | Claim in the comments | Rests on | Status | Establishes | Does not establish |
|---|---|---|---|---|---|
| 1 | Fig. 2e/h/k right-hand bars show the median of within-bin differences in mean expression and whiskers show the across-bin IQR | `plotting.py`, `module_weight_difference_table`; Fig. 2 legend | R | Distribution of binned contrasts | Mouse-level uncertainty or a genotype-by-pseudotime interaction |
| 2 | S3j-l WT and KO curves overlap for much of pseudotime | Supp. Fig. S3j-l | P | Visual overlap of medians/IQR bands | Any quantitative effect size |
| 3 | Module chosen by largest absolute KO-WT mean activity; genes then ranked by absolute KO-WT difference | `nmf.py` l. 131-150, 186-225; Methods l. 824-834 | R | Selection and readout use the same contrast in the same cells | That the direction of change is an artefact |
| 4 | GO uses the 30 most genotype-divergent genes among the 50 highest-loading candidates and the tested HVG background | `02_run_manuscript_analysis.py`, exports of top 30 and background | R | Functional enrichment of the selected 30 | Direction of pathway change or enrichment of the entire module |
| 5 | Methods say the most divergent module was selected; notes say astrocyte module 3 was not chosen solely on that | Methods l. 829-834; `ANALYSIS_NOTES.md` "NMF selection" | R | The two texts disagree for astrocytes | Which module is actually the most divergent (no results in repo) |
| 6 | Components are 5 / 8 / 6 with modules fixed in config; no rationale given in Methods | `config/manuscript.yaml` l. 58-118; Methods l. 817-818 | R | Values are fixed by hand | That results are sensitive to them (untested) |
| 7 | Decipher encoder takes log1p raw counts; default training has no sample covariate; `context_discrete_keys` exists | Package source, via a fetch agent's quoted lines | R (second-hand; not run, not read by me directly) | Depth is not normalised at the encoder | That depth drives any reported difference |
| 8 | KO3 has higher genes and counts per cell and the fewest cells (9,381) | Supp. Fig. S3b, c, e | P | KO3 differs in depth from the other five | That KO3 behaves as an outlier in Fig. 2 |
| 9 | Microglia are in every Decipher fit and are not used in any test | `config/manuscript.yaml` l. 40, 73, 100; Methods l. 798-811; all scripts | R | No control analysis uses them | That their inclusion changed the embedding |
| 10 | The 25% filter acts on imputed values and is probably a no-op | `nmf.py` l. 44-50; package imputation = softmax x library size (fetch agent) | R code; inference not run | Filter is applied to strictly positive values in exact arithmetic | That zero genes were removed (needs the manifest gene counts) |
| 11 | Filter is off for the astrocyte synaptogenic branch; excluded genes differ there | `config/manuscript.yaml` l. 60-61 | R | Inconsistent settings between branches | Any effect on results |
| 12 | Code uses `scdecipher` 0.1.2 (Nazaret et al., bioRxiv 2023); ref. 47 is Xia, Cao & Gao (spatial omics) | `environment.yml`; azizilab README (fetch agent); ms. ref. 47 title | R | Reference 47 does not describe the package in the code | Nothing about the Xia tool itself (paper not fetched) |
| 13 | `02_run_manuscript_analysis.py` l. 143 passes `legacy_binning` to a function that does not accept it | script l. 138-144; `nmf.py` l. 131-137 | R (not executed) | The call will raise `TypeError` as written | That the notebook results are wrong |
| 14 | Repo is one commit, `results/` empty, environment "reconstructed" | `git log`; `ls`; README | R | Figures were not produced by this exact tree | Irreproducibility of the notebook |
| 15 | Gm8797 / AC149090.1 excluded as "genotype-marker genes"; these often mark colony/substrain differences | `config/manuscript.yaml`; `nmf.py` comment; substrain point from memory | R config; **M** for the substrain interpretation | The genes separate genotypes strongly enough to be removed | That WT and KO are not littermates (asked as a question) |
| 16 | Methods list WT as Jackson C57Bl/6 and do not mention littermates | Methods l. 697-698 | R | Littermate status is unstated | That they were not littermates |
| 17 | Input file is `all_no_ko1`; paper shows six libraries incl. KO1 | `config/manuscript.yaml` l. 2; Supp. Fig. S3b-e | R | Naming mismatch | That a sample was dropped |
| 18 | Observed-count lineage score: all 3 KO below all 3 WT | User's plot (excitatory) | P | Complete separation in this lineage for the selected 12 genes | Significance (exact rank p = 0.1); other lineages |
| 19 | Left and right score panels are on different scales; lineage score is not a weighted mean of state scores | `scoring.py` l. 45-67; two calls in script l. 191-208 | R | The two gaps cannot be compared numerically | How much composition contributes |
| 20 | KO postmitotic share about 12 points lower on average; KO mice span about 28-61% | User's composition plot | P | Mean shift with large between-mouse spread | A developmental delay |
| 21 | KO mean score lower in all four states; mice overlap in progenitor and migrating | User's plot | P | Same direction in four state means | Four independent confirmations (same mice, same genes) |
| 22 | The 12 genes were selected for genotype divergence in the same cells | `02_run_manuscript_analysis.py` l. 148-162, 191 | R | Validation is not independent of selection | Size of the selection bias |
| 23 | S3f already shows per-mouse broad fractions. Minimum two-sided exact rank-sum p for 3 versus 3 is 0.10 | S3f and Methods 788–792 | R | Report group differences in percentage points | Equivalence of genotype composition |
| 24 | Fig. 4c pooled neurites: Welch p = 0.0035, means 72.9 vs 57.0 µm; rank test p = 0.12, medians 43.5 vs 40.3 µm | Figure 4 source workbook, sheet Fig_4c | C | Tests concern different features of the measured neurites | Culture-level uncertainty |
| 25 | Fig. 4h/i: both tests significant (Welch 1.9e-4 and 8e-5; MWU 1.6e-4 and 1.6e-5); means 14% and 21% lower | same file, sheets 4h, 4i | C | Robust at the neurite/soma level | Culture-level significance |
| 26 | Source file has no culture identifiers | same file, all sheets (two columns only) | R | Per-culture analysis not possible from this file | — |
| 27 | Fig. 5a: genotype p = 0.040, male contrast p = 0.0051, genotype × sex p = 0.19 | Fig. 5a annotations | R | Lower distance in the observed male comparison | A difference in genotype effects between sexes |
| 28 | Fig. 3 marks RNA FDR; Fig. 6c marks nominal protein significance for GLOD4 and RAP1GAP2; phosphosites tested by Welch | Figs. 3 and 6c legends; Methods 887–895 | R | Protein testing exists. General coverage and multiplicity need clarification | FDR support for all highlighted proteins or sites |
| 29 | Highlighted protein changes are mostly small (colour scale within about +/-0.5 log2) | Fig. 3e-g | P | Approximate magnitude | Exact values |
| 30 | Fig. 3g compares whole-cortex protein with cell-type RNA. Three of five named OXPHOS examples have an excitatory RNA significance star; ATP5MK and ATP5ME do not | Fig. 3g and Results 318–323 | R | Opposite point estimates across readouts for selected subunits | Within-neuron compensation |
| 31 | Fig. 6b tests GO enrichment in the human community. Fig. 6c displays 11 orthologues, all starred in mouse excitatory neurons | Results 445–463; Fig. 6b/c; Methods 987–995 | R | Human enrichment and descriptive mouse overlap | Excess overlap among all tested orthologues or isoform-specific human regulation |
| 32 | MitoTracker CMTMRos read after fixation; no depolarisation control described | Methods l. 926-929, 944-946 | R | Control not described | That the signal is not potential-dependent |
| 33 | Ref. 14 is a graphene paper; ref. 7 lacks authors; l. 253 cites 33,34 where list has 39,40; placeholders at l. 1005-1007 | Reference list; text | R | Editorial errors | — |
| 34 | Refs 17-18 are weak sources for the AD/PD statement | Reference list l. 1088-1094 | R titles; judgement | Titles are off-topic for a general statement | — |

## Adversarial pass (done after drafting)

Wording checked for claims stronger than the row supports. Changes made:

- "curves overlap" limited to "for much of pseudotime", and marked as read from the figure (row 2).
- "the filter does nothing" changed to "probably removes no genes; the manifest gene counts will confirm" (row 10).
- "the script has never been run" changed to "will stop with an error as committed" (rows 13-14).
- "not littermates" kept strictly as a question (rows 15-16).
- "driven by a few long neurites" changed to "depends on the upper tail of the distribution" (row 24).
- Removed any statement of how much of the lineage score gap is due to composition (row 19).
- "cannot be significant" for Fig. 2b kept, since it is arithmetic for 3 vs 3 (row 23).
- The initial protein-testing comment was superseded after checking the nominal protein stars in Fig. 6c (row 28).
- "The mitochondrial phenotype holds up" changed to "most consistent cellular result ... at the neurite and soma level" (rows 25-26).
- mRNA/protein divergence made conditional on per-protein testing (rows 28, 30).
- "PLS-DA will separate" changed to "is expected to separate" (row 28).
- "likely to survive" per-culture analysis changed to a conditional (row 25).

## Revision of 11 December 2026: Figure 2 points rewritten from the robustness check

The Figure 2 points (1–5), the summary, the strengths list, the Methods list and the closing requests were rewritten after the checks in `reviewer_note_robustness.md` were run on the three objects from the Drive folder. Rows below point to rows of `claims_ledger_robustness.md` (prefixed RL), where the source table or log for each number is named. Rows 8, 10, 13, 17 and 18–21 above are superseded by measured values; rows 1–7, 9, 11, 12, 14–16 and 22–34 still stand.

Status key as above; **RL** = number taken from the robustness ledger row named, whose source file was re-read or recomputed on 11 December.

| # | Claim in the revised comments | Rests on | Status | Establishes | Does not establish |
|---|---|---|---|---|---|
| 35 | Interneurons: of the module's 50 highest-loading genes, 47 are lower in KO in raw counts and 27 are significantly lower per mouse; 6 of the 12 figure genes pass (Lsamp, Foxp2, Ctnna2, Robo1, Dlg2, Kcnd2) | RL C8, C10, C11 | RL | The module as a whole is lower in KO at mouse level | Independence from selection (same cells and mice) |
| 36 | Of the nine interneuron genes named in the text (l. 245–246), Dcc, Meis2 and Satb2 do not pass; Dcc log2FC −0.05, p = 0.73, only one KO mouse below the WT range | RL C10, C19; manuscript l. 244–247 re-read | RL + R | Three named examples lack mouse-level support | That they are unchanged |
| 37 | Bar length in Fig. 2h correlates weakly with the raw-count difference (rank correlation 0.33) | RL C19 | RL | Imputed differences are a poor guide to effect size in this lineage | — |
| 38 | Related interneuron module recovered across 4–12 components. Omitting each mouse on the fixed six-mouse fit keeps the contrast first and retains 9–12 figure genes | RL C1, C2, C6 | RL | Rank sensitivity and omission sensitivity are separate | Recovery after fitting to five mice |
| 39 | After refitting Decipher four times a related module recurs (5–7 of the 12 genes) while the automatic pick differs | RL C14, C15 | RL | The programme persists; the list is fit-dependent | The related module is identified by its overlap with the figure genes |
| 40 | Interneuron progenitors: 26.5, 26.5, 30.3% (KO) vs 15.7, 17.1, 22.6% (WT); holds with four other clustering seeds and in four refits | RL C16, C17, C20 | RL | Separated 3 v 3 under every clustering tried | Exact p is 0.1; same cells and mice each time; one age; dissection-sensitive |
| 41 | All three KO below all three WT on the observed-count score in the interneuron lineage as well as the excitatory | `robustness_check/tables/interneuron_figure12_repo_score_by_mouse.csv`, `excitatory_figure12_repo_score_by_mouse.csv`; RL C13, D12 (per-mouse values) | RL | Separation in both neuronal lineages for the selected genes | Significance; independence from selection |
| 42 | Manuscript wording for Fig. 2e is "Most top-weighted genes were reduced"; the 12 genes are the most divergent of the 50 highest-loading, not the top-weighted | RL G11, G6 | RL + R | "Top-weighted" is inaccurate; the claim itself is limited to a subset | — |
| 43 | Excitatory: 11 of the 12 are lower in raw counts, 22 of the 50, and the module's mean activity is higher in KO | RL D1, D2, D10 | RL | The 12 do not describe the module | — |
| 44 | Excitatory: 7 of 12 pass per mouse (Ptprd, Satb2, Cadm2, Nrg3, Ralyl, Dlg2, Dab1); Nrxn1 (0.14) and Mef2c (0.15), named in the text, do not | RL D10; manuscript l. 238–239 | RL + R | A selected gene set is lower in KO at lineage level | Independence from selection |
| 45 | Close excitatory match at 7–12 of the 4–12 components tested. Fixed-fit ranking changes in three of six mouse omissions. One shuffled partition gives a larger selected-gene difference | RL D3, D6, D9 | RL | Sensitivity to module selection | Instability of the list under tie-preserving binning |
| 46 | Observed versus common mixtures on the plotted standardized score: excitatory −1.344 to −0.937 (70%), interneuron −1.381 to −0.948 (69%); complete separation both times. Weighted state-log-expression scores retain 62% and 73%, respectively | RL C13/C13b, D12/D12b; `robustness_check/tables/mixture_scores.csv` | C | Lower mean scores persist at the same state mixture on both scales | Causal attribution or independent validation of the selected genes |
| 47 | Postmitotic share KO 43, 61, 28% vs WT 51, 60, 58% | RL D16 | RL | Two of three KO mice have fewer postmitotic cells | A delay; separation |
| 48 | Within single excitatory states at most one of the 12 genes is significant | RL D11 | RL | No stage-specific mouse-level support | That there is no within-state effect (direction negative for 9–11 of 12) |
| 49 | The four excitatory states reproduce exactly with the recorded seed; with each of four other seeds the synaptogenic cells split between the postmitotic and migrating clusters; same in a rebuilt graph and three refits; a cluster with 96–100% of them appears at one resolution per fit between 0.15 and 0.3; Slit3 and Nrp1 highest in them | RL D13, D14, D18–D20; RL B5 | RL | The synaptogenic state at resolution 0.1 depends on the seed; the cells are a recoverable group | Behaviour for seeds not tried |
| 50 | The configured trajectory passes through the synaptogenic cluster, so state proportions, within-state tests and pseudotime inherit the dependence | RL D21 | RL | Which results are affected | By how much (not measured) |
| 51 | Astrocyte object: clusters only; run dated 10 December against March for the neuronal objects | RL E1 | RL | Fig. 2i–k cannot be regenerated from it | That it is not the fit behind the figure |
| 52 | Astrocyte refits (three): a module with Nrg1, Csmd1, Nkain2 and Cadm2 in every refit, lower in every KO mouse than in any WT mouse, 5–6 of the 12 figure genes | RL E5, E5b | RL | A related programme returns on refitting | Independent confirmation; label shuffling not run for astrocytes |
| 53 | Astrocytes at mouse level: only Ftl1 passes, in the whole lineage and along either branch; none of the nine genes named as reduced does | RL E3, G7, G12 | RL | No mouse-level support for individual reduced genes | A test of divergence along pseudotime |
| 54 | Fig. 2i labels Stressed (902 cells in the object), whereas Results 250–253 and S3i describe three states | RL E7, E8; Fig. 2i and S3i | R + RL | Need branch inclusion and original fit | Whether stressed cells contributed to the published curves |
| 55 | Pseudotime correlates with counts per cell (−0.57 excitatory, −0.50 interneuron); ko4 has the highest median depth in every lineage (1.7–2.5× in excitatory cells) | RL C18, D17, G2 | RL | Depth and pseudotime are associated downstream of Decipher | That the integration step causes it (not re-run); that ko4 is KO3 (by eye) |
| 56 | Refits without microglia give the same interneuron and astrocyte results | RL C14, C15, C17, E5, E5b | RL | The microglia do not drive those two results | Anything for excitatory cells, where the refit gave three clusters and no trajectory |
| 57 | The 584 microglia are the same cells in each object and no reported result uses them | RL B6, B7 | RL | — | — |
| 58 | A fourth KO library, ko1 (14,605 cells by the notebook's own comment), was loaded and dropped with no reason recorded | RL G1 | RL | A library was excluded | Why |
| 59 | Gm8797 and AC149090.1 are the two most significant genes in every lineage, about 20-fold and 3-fold higher in KO | RL F3 | RL | These genes differ strongly by genotype | What they mark; the colony/substrain reading stays **M** (row 15) |
| 60 | In all three lineages most significant mouse-level changes are increases; 55–60 of 76 ribosomal-protein genes are significantly higher; six OXPHOS/mitochondrial examples are higher in all three | RL F1, F2 | RL | Over-representation of ribosomal-protein genes among increases | Biological versus technical origin; mitochondrial genes not tested as a set |
| 61 | Script fix committed on the review branch (8429692); the two pipeline scripts were not run end to end | RL A5, A6 | RL | — | That the scripts regenerate the stored objects |
| 62 | The 25% filter removes no gene in either neuronal lineage | RL (reproduction section; `logs/nm1_check.log`) | RL | Confirmed for excitatory and interneuron | Astrocyte branches (no imputed values in the shared object) |
| 63 | With a different NMF initialisation the same interneuron module ranks third | RL C4 | RL | The selection rule depends on how activities are scaled | — |
| 64 | 26% of excitatory cells sit at the maximum pseudotime and fall outside the last bin; the gene list is the same either way | RL D8, B1 | RL | — | — |
| 65 | GO terms named in the text for Fig. 2d and 2g are returned by the script | RL B3, B4 | RL | Terms reproduce | Plotted values |
| 66 | Supp. Fig. S3j-l draws each replicate as a thin line, as a mean z-score of the top 12 genes; WT and KO overlap for much of the excitatory and astrocyte panels, and KO lies below WT over most of the interneuron panel | supplement legend (j–l) re-read; panel viewed 11 Dec | R legend; **P** for the overlap | Replicate-level curves exist in the supplement | Which values are plotted (no code for this panel in the repo) |
| 67 | The repository has no code for the S3j-l curves; `plot_all_module_activities` draws a median and IQR per genotype | `src/nm1_trajectory/plotting.py` l. 87-160; repo search for "top 12"/z-score | R | The panel cannot be regenerated from the repo | — |
| 68 | Supp. Fig. S3i shows three astrocyte states (Homeostatic, Cycling glia, Synaptogenic) | panel viewed 11 Dec | P | The figure matches the text's three clusters; the object has a fourth | — |
| 69 | Decipher's count model scales expected expression by each cell's library size; the fit has no mouse covariate; `context_discrete_keys` is not exposed by `decipher_train` | RL G9 (installed source, scdecipher 0.1.3) | RL | Point 5's description of the model | Read in 0.1.3, not the pinned 0.1.2. Supersedes the "no depth or sample term" wording; row 7 above (encoder takes log1p raw counts) stands |
| 70 | Depth–pseudotime correlation is present within every mouse (ExN −0.34 to −0.59; CIN −0.44 to −0.59), weak within states (CIN −0.13 to −0.24; ExN +0.25, −0.03, −0.26) except ExN Synaptogenic (−0.56); progenitors have about three times the median counts of postmitotic neurons (6,193/1,967 = 3.1; 6,782/2,326 = 2.9) | RL G13 | RL | Within each mouse the excitatory postmitotic correlation is near zero (−0.10 to +0.07) and the synaptogenic correlation is negative (−0.70 to −0.27) | Cause of the association or the share attributable to state differences |
| 71 | Interneuron matched programme lower in KO in all four refits of the same six mice; not independent of the selection | RL C15 | RL | Robustness to the model fit | Independent confirmation |
| 72 | Fig. 5: genotype effect on total distance p = 0.040; genotype-by-sex interaction p = 0.19; centre entries and centre distance genotype p = 0.11 and 0.45 | row 27 (Fig. 5 annotations) | R (earlier) | Insufficient evidence that the effect differs between sexes | That the sexes do not differ |
| 73 | Ties preserved: 11/12 excitatory and 10/12 interneuron genes with equal bin weights, 12/12 in both with width weights | RL C7, D7; `robustness_check/logs/binning_results.txt` | C | Stability on fitted neuronal representations | Stability of module discovery or developmental state order |
| 74 | DIV3 KO width is lower in S4h, opposite to Results 394–395; total length and endpoints are higher relative to WT at DIV3 and lower at DIV5 | S4h–p and legend; Methods 951–954; Fig. 4 workbook lacks S4h–p | R + P | Difference relative to WT on separately fixed coverslips | Arrest of individual neurites or a culture-level interaction |
| 75 | Fig. 5f: all seven named genes have negative estimates in both neuronal classes; only Pbx3, Atxn1 and Astn1 are starred in both | Fig. 5f and Results 430–432 | R | Direction and FDR support can be distinguished | Individual association with behaviour in separately studied adult mice |
| 76 | Fig. 6d is explicitly a proposed model; Discussion 568–569 identifies mitochondrial causation of neurite changes as untested | Fig. 6d legend, Discussion, title and abstract | R | Narrow the title and abstract while retaining the model | A generic rescue alone demonstrates chromatin-mediated coupling |
| 77 | Fig. 1k reports no significant TF-family motif enrichment in promoter-loss peaks | Fig. 1k and Results 166–169 | R | Motif result in fibroblasts | A TF-independent mechanism |

## Adversarial pass on the revision (11 December 2026)

Done as a separate step after the rewrite, checking each sentence of points 1–6, 10 and the Methods list against rows 35–68.

- "No panel shows the three mice per genotype" was wrong for the supplement: S3j-l shows replicates as thin lines. Limited to Figure 2, and S3j-l described as it is (rows 1, 66).
- "The S3j legend calls the curve the activity of the module; it is the mean of 12 genes": the legend itself says it is shown as the mean z-score of the top 12 genes. Reworded to say that for the excitatory lineage those two things differ, and the request changed from rewording the legend to retitling the panel (row 66, 43).
- "This is the best-supported single-cell result in the paper" → "of the three trajectory results"; Fig. 2b and the pseudobulk columns of Fig. 3 were not re-run.
- "the automatic selection sometimes picks a different module" → it does so in all four refits; and the related module is now said to be identified by its overlap with the figure genes (row 39).
- "holds under every clustering I tried" now lists what was tried and that it is the same cells and mice (row 40).
- "appears only with seven or more components" limited to the 4–12 tested (row 45).
- "four other random seeds" → "the four other random seeds I tried"; "will get three states … the population is in fact there" → "may get … can be recovered" (row 49).
- Astrocyte refits: added that they are not a replication (row 52).
- "gives the same interneuron and astrocyte results" without microglia → "the same pattern" (row 56).
- "positive for every gene" → "never zero" for the imputed values, with the confirmation limited to the two neuronal lineages (row 62).
- Kept as questions, not statements: littermate status and what Gm8797 and AC149090.1 mark (rows 15, 16, 59); that ko4 is KO3 ("appears to be", row 55).
- Removed from the earlier version: every request for an analysis that is now done (fixed-mixture adjustment, per-state pseudobulk tests, stability across components and seeds, per-mouse tables for the other lineages), and the closing offer to run them.

## Changes after a second external assessment (11 December 2026)

- Point 5 rewritten. The statement that Decipher "has no depth or sample term" was wrong and is corrected (row 69). The request to refit with a mouse covariate is removed, because the public training call does not expose one. The within-mouse and within-state analysis was run and is reported (row 70); the heading now states its result.
- Point 1: "its existence is not an independent finding; its direction is" replaced. The direction check used the same six mice as the selection, so it is described as a robustness result (row 71).
- Point 8: "post hoc tests that the ANOVA does not license" removed; the point now rests on the interaction term alone, and the heading says what the data show (row 72).
- The within-mouse association rules out differences between libraries as the sole explanation. The mouse-by-state correlations describe how the association varies across the stored states. They do not estimate the share attributable to those states.

