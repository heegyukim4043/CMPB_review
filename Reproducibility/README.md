# Analysis code for brain MRI graph neural networks

## Reading this repository

Run `python -B -X utf8 verify.py` from the repository root after installing the pinned dependencies. It creates a temporary input archive for older programs and checks new outputs away from the distributed data. See the [main instructions](../README.md) and [current source crosswalk](../docs/reference_map.csv).

The two directories are siblings. The V7 submission and earlier analytical releases use different numbering. The source tables, output text, historical instructions and script comments retain legacy references. Resolve a paper by DOI or screen_id. The reference map covers the component and fusion sources. The subdirectory `CMPB_V3` preserves the name used in the received data.

The runner uses the same analytical files as the supplied CSN code archive. It runs `selection_sensitivity.py` and `evidence_check.py` in an isolated workspace and compares the three outputs with `Supplementary_Data/CMPB_V3`. Run the latter in an empty directory if invoking it directly. It writes two CSV files in the working directory. The reference console log is `checks/evidence_log.txt`.

The manual commands below describe earlier releases. When a command needs `Review_Data_CSN_final.zip`, build it from the root with `python -m zipfile -c Review_Data_CSN_final.zip Supplementary_Data` in a fresh copy. The standard runner does this automatically in temporary storage.

## Twelve reports in the exploratory component analysis

The first column is the screen_id. Use it or the DOI to distinguish reports with the same first author and year, including B1501 and B1554.

| Report | First author and year | Contrasts | Full gains | Reversals | DOI |
|---|---|---:|---:|---:|---|
| B0349 | Xie et al. (2026) | 4 | 4 | 0 | [Source](https://doi.org/10.1016/j.bspc.2026.110842) |
| B0435 | Wu et al. (2026) | 8 | 8 | 2 | [Source](https://doi.org/10.1016/j.eswa.2025.131003) |
| B0558 | Lang et al. (2025) | 3 | 2 | 2 | [Source](https://doi.org/10.1016/j.neucom.2025.131509) |
| B1436 | Fu et al. (2026) | 1 | 1 | 0 | [Source](https://doi.org/10.1109/tbme.2026.3670101) |
| B1501 | Li et al. (2025) | 16 | 16 | 0 | [Source](https://doi.org/10.1109/tim.2025.3551032) |
| B1503 | Liang and Jia (2025) | 5 | 5 | 0 | [Source](https://doi.org/10.1109/tim.2025.3568941) |
| B1538 | Zhu et al. (2024) | 16 | 16 | 3 | [Source](https://doi.org/10.1109/tmi.2024.3363014) |
| B1554 | Li et al. (2025) | 16 | 16 | 0 | [Source](https://doi.org/10.1109/tmi.2025.3584231) |
| B1557 | Chen et al. (2026) | 3 | 3 | 0 | [Source](https://doi.org/10.1109/tmi.2025.3617310) |
| B1595 | Xu et al. (2023) | 8 | 8 | 1 | [Source](https://doi.org/10.1109/tnsre.2023.3275608) |
| B1612 | An et al. (2024) | 1 | 1 | 0 | [Source](https://doi.org/10.1109/tnsre.2024.3450443) |
| B1616 | Yuan et al. (2025) | 32 | 30 | 9 | [Source](https://doi.org/10.1109/tnsre.2025.3564983) |

## Recalculate the review

The resulting Supplementary_Data and Reproducibility directories should be siblings. From their parent directory run the following commands with Python 3.9 or later. The first six checks use the standard library and require no network or individual-level data.

~~~text
python -X utf8 Reproducibility/check_results.py Supplementary_Data
python -X utf8 Reproducibility/sensitivity.py Supplementary_Data
python -X utf8 Reproducibility/robustness.py Supplementary_Data
python -X utf8 Reproducibility/alternatives.py Supplementary_Data
python -X utf8 Reproducibility/reversal_sensitivity.py Supplementary_Data
python -X utf8 Reproducibility/check_figure_data.py Supplementary_Data
~~~

Compare the first command's output with Reproducibility/verified_results.txt. The second recalculates all 43 scenarios in D32. Changing the directory argument lets you use another local copy of the CSV files. The checks cover search totals, eligibility, linkage, report-level summaries, prediction targets, cross-question comparisons, sensitivity analyses and aggregate experimental results.

D03 has 1,776 primary rows, 11 further rows in the extended analysis and two alternative site means. The latter replace site-specific results. The 146 post hoc observations are separate. See the data README for the full denominator definitions. Compute differences, directions and medians at stored precision before rounding percentage points to two decimals and AUROCs to three.

The third command reads D01, D03, D36 and D37, recomputes the six summaries and all 387 report omissions in D35, verifies the component differences and reversal flags, then regenerates and compares all 33 rows of D38. Compare stdout with verified_robustness.txt. D36 and D37 are the transcribed input tables. Recomputing the analysis does not verify the original transcriptions or independence of cohorts. The weighting schemes change the contribution of correlated observations. No significance test of independence is implied.

The fourth command reconstructs D39 directly from the four scores in each D36 row, checks the common source cells within each family and compares the counts of negative, tied and opposite-sign alternatives. Compare its output with verified_alternatives.txt. Two ties remain in the denominator. A reversal requires a strictly positive full difference and a strictly negative alternative difference. These are descriptive results from a post hoc sample.

The fifth command derives D40 and D41 from the four D36 scores and checks D39 membership. It verifies the strict inequalities at 0, 0.5 and 1.0 pp, equal weighting of families and reports, seven leave-one-report-out estimates and the threshold analysis after omitting B1616. Compare stdout with verified_reversals.txt. The fixed denominator for the threshold analysis in Section S4 is 110 positive full differences. The family analysis in Section S4 uses 49 families with two alternatives and tests for strictly opposite alternative signs at zero. The two analyses have different units.

The sixth command checks legacy numeric panels in Figs. 4, 7 and 8 and the archived masking and overlap results against the analysis tables and the plotting values in data/Figure_values.json. The archived transcription in data/Fig5A_Zhu.csv covers 32 paired configurations for each of three metrics in Table IV of Zhu et al. [57] (B1538, DOI 10.1109/TMI.2024.3363014). Only the 32 matched accuracy pairs enter the primary temporal analysis. For Fig. 7B the check averages the six site estimates in D19 for each training condition and aggregation rule. Bootstrap endpoints use the supplied aggregate estimates. For the overlap described in Section S5, it reconciles the two report sets in D15 with D16. Compare stdout with verified_figure_data.txt.

## Configuration analysis in Rev26I

Run the additional checks below from the parent directory. The first command checks the RQ2 amendment. The second checks all 488 flags, the D45 example and the statistics in Sections S3–S4 and Fig. 6. It requires NumPy. We used Python 3.9 and NumPy 2.0.2 with the default generator seeded at 20261221. Keep the full sequence to reproduce the simulation stream. Supply an existing empty directory as a second argument to configuration.py to save the D43 and D44 outputs. The script refuses to overwrite a file. For all commands use UTF-8 and keep assertions enabled.

~~~text
python -X utf8 Reproducibility/check_contexts.py Supplementary_Data
python -X utf8 Reproducibility/configuration.py Supplementary_Data
~~~

See verified_contexts.txt and verified_configuration.txt. The estimates use resampling at the report or assumed-group level. The additive simulations use independent errors per cell per contrast even if a source value is reused. The simulation does not estimate any source study's noise variance.

The current Figure 2 uses Zhu Table IV. Fig5A_Zhu.csv and the old Fig. 7A identifiers are historical. Historical figure identifiers 5, 6 and 7 inside Figure_values.json denote the temporal and fusion panels in Figs. 7 and 8 and the archived masking analysis in D18, respectively. The latter appears in summary form in Section S6.

## Sensitivity to errors in recorded scores

Run from the directory containing both extracted folders.

~~~shell
python -B -X utf8 Reproducibility/check_extraction_robustness.py Supplementary_Data Reproducibility/data --out sensitivity_tables
~~~

Python 3.9 or later suffices. Compare stdout with `Reproducibility/verified_extraction_robustness.txt` as UTF-8 lines. The optional output directory receives eleven CSV files. Give a new path to preserve earlier runs.

### How the comparisons enter each check

1. **Coverage.** The code recalculates the differences of all 1,318 RQ1–RQ3 rows in D03. RQ3 uses the better single modality. D12 supplies signed and absolute differences, D13 supplies both scores and the difference, and D14 supplies three scores and the difference. Of the 1,318 rows, 1,298 have linked entries. The remaining 20 comprise nine generator and 11 recovery comparisons. D13 and D14 also have rows outside D03. The script checks D36 internally and compares both score pairs with D03 for 108 contrasts. Five exploratory contrasts come from B1503. The rounding tolerance is 0.0051 percentage points.
2. **Source reconciliation.** The 206 comparisons came from 16 reports selected after extraction. All four corrected comparisons belong to primary RQ2. Two use the same score in B1616. The code compares the recorded candidate values with the reconciled values. It does not reread papers. A two-sided binomial interval under independent, identically distributed sampling is included only to explain the historical choice of 4.9%. Selection, dependence and the absence of RQ3 comparisons preclude using it to estimate a review-wide error rate. A separate calculation substitutes the earlier paired scores under the current selection rule. It applies the same substitutions to all linked uses in D36.
3. **Fixed budgets.** The scenarios allow replacement of at most K rows, where K is the ceiling of the nominal share times the number of analyzed rows. The shares are 4.9%, 10% and 20%. For RQ1 the lower bound replaces the largest K absolute differences with zero. The upper bound replaces the smallest K with 100 pp. For RQ2 and RQ3 the code changes up to K indicators in the same direction. The denominators remain fixed.
4. **Whole reports.** Place reports in uniformly random order without replacement. Stop as soon as the selected reports cover at least K rows. Selected gains become nonpositive. Other signs do not alter the gain count. For each possible last report, count subsets of earlier reports by size, rows and gains. With R reports, a specified set of j predecessors followed by a specified last report has probability 1 / [R × choose(R−1, j)]. Sum the probabilities of sets with fewer than K rows that reach K with the last report. This gives the full distribution and avoids simulation error. The 2.5th percentile is the smallest share with cumulative probability at least 0.025. A separate calculation maximizes the number of gains lost under a hard cap of K covered rows. The two rules differ whenever the last report takes coverage above K.
5. **Tipping points.** Reduce the unweighted pooled share by selecting reports with the largest counts of gains. To reduce the mean of report proportions, select reports with the largest within-report shares. All denominators stay fixed. A separate two-sided sign test excludes zero report medians and assumes independent, equiprobable report signs under the null. Its tipping count switches positive medians to negative. Data and author overlap can violate this assumption. The test does not evaluate extraction accuracy.
6. **A single source score.** The key is report, table location, task and row. The 113 directed contrasts use 105 four-score sets and 312 unique scores. Vary one score within the stated bound, propagating that change to every occurrence. Recalculate the number with d1 > 0 and the number satisfying both d1 > 0 and d0 < 0. Ties do not count as reversals. The code visits both endpoints, all sign boundaries and a point on each side of a boundary using half-hundredth steps. All inputs lie on the 0.01 pp grid. A score shared by contrasts receives one common shift. Different scores can generate different individual vulnerabilities. Summing those vulnerabilities cannot give the attainable range for one erroneous score.

7. **Tied scores.** D36 contains two ties in the alternative configuration (C039 and C043) and one in the full configuration (C015). A tie in the alternative counts in the denominator when the full difference is positive. A full-configuration tie stays outside the denominator. The eight rows in the tie analysis keep or change each tie in the direction that can affect the count, preserving all nonzero signs. A shift of 0.001 pp is a device for assigning a sign. The original unrounded scores are unknown. These scenarios allow multiple simultaneous changes and are separate from the one-score check. The baseline remains 17/110.
8. **B0660 orientations.** Adding the temporal direction alone gives 18/112. Adding the spatial direction as well gives 19/114. The second result reuses scores from the first direction.

### Output files

| File | Interpretation |
| --- | --- |
| coverage.csv | Keys shared by D03 and each analytical subset |
| corrections.csv | Candidate pairs affected by prior corrections |
| reference_only.csv | Independent binomial calculations for context only |
| candidate_counterfactual.csv | Earlier and reconciled cells under the same inclusion rule |
| row_bounds.csv | Deterministic replacement ranges |
| whole_reports_exact.csv | Coverage, hard cap, stopping distributions and majority shares |
| tipping.csv | Thresholds with fixed denominators and report sign tests |
| tie_scenarios.csv | Eight sign assumptions for three exact ties. A zero flag retains an observed tie. |
| one_cell.csv | Attainable counts and proportions as a single score changes |
| one_cell_witnesses.csv | One explicit shift for each attainable numerator and denominator |
| individual_vulnerability.csv | Contrasts that can change, considered one at a time |

These calculations condition on the extracted records. They cannot quantify missed comparisons, errors in classifying designs or agreement between reviewers.

### Rebuilding D42 with local source files

D42 contains search flags, not validated eligibility assessments. The screen was refined using the original examples. Full-text sources are not redistributed. With the same licensed library, run the following command on a new output path. The library needs Source_library_index.csv with screen_id, volume, member, type and sha256 fields plus the indexed ZIP volumes. Each member is checked against its digest. We used PyMuPDF 1.26.5 and lxml 6.1.1. The switch and caption rule is table_screen. The preliminary numerical screen is candidate. See Section S3. No private source files are required to verify the counts from D42.

~~~text
python -X utf8 Reproducibility/screen.py LIBRARY "Review_Data_CSN_final.zip" screen_again.csv
~~~

## Source passages

source_screen.py provides scan(texts, query), where texts is the ordered list of page strings or text blocks for the relevant version of a paper, and query is RQ1, RQ2, RQ3 or RQ4. Text extraction, wording and image-only tables affect retrieval. The search helpers identify passages for review. Neither these helpers nor the numerical checks provide independent eligibility assessment or re-extraction of source results.

## Synthetic positive control

~~~text
python -X utf8 Reproducibility/code/positive_control.py
~~~

The script uses the temporal model in code/ABIDE/models/temporal. data/Synthetic_design.json records the design, seeds and environment. data/Synthetic_test.csv contains predictions for synthetic test cases. D20 supplies summaries by seed. Reruns write to synthetic_output. The original environment included Python 3.9.13, NumPy 2.0.2 and PyTorch 2.8.0+cpu. Install scikit-learn and Matplotlib as well.

## ABIDE I experiments

The files exclude individual images and predictions. See Section S6 and the ABIDE preprocessing scripts for input preparation. Place the phenotype file and site-specific preprocessed inputs under code/ABIDE/models/temporal/abide_pcp, following the names in fetch_abide_aal.py. Use a private working directory because the script generates participant-level files.

~~~text
python -X utf8 Reproducibility/code/ABIDE/rerun.py
~~~

Use --download only to obtain the public inputs and --extra for additional sensitivity analyses. The temporal and masking model directories contain the shared model and regional perturbation routines. Input versions, hardware and numerical libraries can affect retraining. The aggregate checks above do not retrain the networks.
## Reading the ABIDE I conditions

All conditions used the first 108 time points. The training seeds affected weight initialization and the order of training examples. The within-participant permutation of windows is a separate operation. Figure 7B compares both fixed-model and separate-training estimates. Table S6 describes test-time reordering with weights held fixed. See D18 and manuscript Sections 6.3–6.4 for masking details.

## RQ2 amendment and provenance

The primary temporal analysis covers 342 comparisons from 51 reports. After inspecting the initial results, we expanded the set of 247 by including all 95 additional contrasts in the candidate register that matched both a task and a target component in the earlier extraction. Each pair changes the temporal component while holding the other modules fixed. Inclusion did not depend on the sign. The original extraction did not sample backgrounds uniformly. The amendment covers five reports and does not establish completeness across the literature.

Filter D13 on temporal_primary = 1. Keys starting with RQ2-CTX- identify the 95 additions. Each D03 note specifies the comparison and its reference key. D30 carries forward the task classification of that reference. Of the 95, 60 retain provisional labels. The 75 new d0 links in D36 identify reused pairs. Never count D36 as additional accuracy observations.

The Reproducibility directory includes data/RQ2_contexts.csv and data/Source_check_206.csv with candidate IDs, table locations and the four source corrections. The remaining 22 RQ2 candidates came from reports outside the earlier primary set. Four further comparisons from Zhu et al., Table V, came from a separate check. These 26 contrasts enter sensitivity analyses only. Section S5 summarizes the 22-comparison extension. The context checks cover both extensions. The 89 RQ1 candidates also remain separate. The 146 observations in D29, D33 and D34 constitute a distinct supplementary analysis.

Run python check_contexts.py after extraction. It joins the source register to D03, D13, D30 and D36, reproduces the preceding and revised estimates, and checks the sensitivity scenarios including the remaining 22 and the four Table V comparisons. Compare its output with verified_contexts.txt. The code checks transcribed data. Original journal PDFs are not distributed.

## Checks for the seven-section supplement

Use the same parent directory as above, keeping a copy of Review_Data_CSN_final.zip there. Each command takes a new, empty output directory. We tested these two scripts with Python 3.12, NumPy 2.3.5 and SciPy 1.17. The checks use aggregate data only.

~~~text
python -B -X utf8 Reproducibility/check_S4.py "Review_Data_CSN_final.zip" results_s4
python -B -X utf8 Reproducibility/check_supplement.py "Review_Data_CSN_final.zip" results_supp
~~~

Reference outputs for these commands are in checks/. Floating-point calculations of the interval limits and simulated quantiles may differ slightly across numerical libraries. Use a tolerance of 1e-7 for those values. Integer counts should agree exactly.

### S3. Source selection and scope

The files data/S7b_source_index.csv and D37 retain historical citations. See ../docs/reference_map.csv for the current manuscript numbers. The stored D42 flags identify 287 reports, including all 12 reports used to refine the screen. Of 201 reports without the flag, five had earlier priority and five appeared in the primary temporal set in D13 or RQ2 in D33 or D34. The sets overlap by one report. The nine targeted assessments in data/S3_targeted_check_9.csv are limited to the indicated locations. This purposive sample cannot identify the overall miss rate.

For B0660 (Li et al., Tables 3 and 4), data/S3_B0660_TAM.csv contains transcribed scores for the pretraining experiment. The target is attention-based rather than random temporal masking. The two backgrounds are the model's original spatial masking rule and random spatial masking. The labels y00, y10, y01 and y11 correspond to SRM + TRM, w/o/SCM, w/o/TAM and TAGSC. Comparisons AX031 and AX032 in D33 provide the two full-configuration pairs. The alternative pairs come from the supplied table transcriptions. The script checks both tasks and does not generate a second orientation. Participant assignments remain unverified. B0634 is a different Li et al. report on an inter-window constraint. The conditional counts for each and both extensions are kept separate from D36. The denominator comprises full-configuration gains. A strict reversal at threshold t requires d1 > t and d0 < −t.

### S4. Shared scores

The orientation table gives frequencies over all 256 ways to retain one focal component per four-score set. The simulator identifies a cell by report, table location, task and row. It treats 452 score entries as 312 distinct cells. Model A fits an additive model separately for each contrast and generates independent errors. Model B keeps the separate fits but shares the error for a reused cell. Model C fits all cells jointly by projecting scores onto the solution space of the additive constraints, then adds one error per distinct cell. The 113 constraints have rank 105. Each setting uses 20,000 Gaussian draws with seed 20261221 and recounts positives in each draw. These are hypothetical noise models. The percentiles describe simulated outcomes under each model. Table S4 retains the separately archived D44 simulation and its seed. The new simulations do not replace it.

### S4. Sign flips and paired differences

1. S4_exact_sign_flips.csv. For each contrast calculate I = (y11 − y01) − (y10 − y00). Average I across alternatives within a family, then across families in each unit. Compute the equally weighted mean across units. Enumerate every sign vector and count absolute means at least as large as the absolute observed mean. Two-sided probabilities are 58/4096 for reports, 28/256 for assumed research groups and 16/256 for data sources. This procedure assumes independent sign-symmetric unit means under the null. It does not test the proportion of reversals.
2. S4_paired_SD_scenarios_368.csv. The input data/SD_inputs_23.csv provides marginal SDs in percentage points in the same order as D36. The 23 contrasts come from B0558, B1436, B1554 and B1557. The published SDs were carried over from the prior study archive. The rerun does not independently validate the transcriptions. The upper effective sample size is an assumption. The number of independent samples was unverified.

For each contrast, assume a common correlation ρ for the four scores, using −0.30, 0, 0.50, 0.80, 0.90, 0.95, 0.99 or 1.00. Use n = 2 and the row-specific upper scenario of 5 or 10. For two scores A and B the assumed variance of the paired difference is (sA² + sB² − 2ρsAsB)/n. The code constructs the four-score covariance matrix to obtain the corresponding variance for I. It calculates the lower endpoints of two-sided 95% Student t intervals with n − 1 degrees of freedom. The flag requires positive lower endpoints for d1 and −d0. Only C013 and C014 meet this criterion, each at ρ = 1 and n = 5. Only two of 17 observed reversals had marginal SDs available. The calculation is a sensitivity exercise, with no multiplicity correction or claim of participant-level significance.

### S6. Interval sources

data/S6_order_summary_5.csv contains only aggregate estimates and quantiles from the original five-condition run. For each site and diagnostic group the analysis resampled participants with replacement 2,000 times, preserving conditions. Site seeds were 13007 through 13012 in the order NYU, PITT, UCLA 1, UM 1, USM and YALE. The five-condition ordered AUROC upper limit is 0.602562. In D19 the paired_control run uses seed 412013 and gives 0.603522. Each is rounded from its own run. The ordered_model_shuffled_test condition computes AUROC after averaging predictions. The mean of the 16 order-specific AUROCs is a different statistic.

The five-condition summary provides the aggregate figures used by S6. Recomputing those quantiles requires the original held-out predictions or a full rerun. No participant predictions, images or licensed full texts are distributed here.

### S5. Temporal comparison sets

Use D32 T19 for the 23 additional architectural comparisons (325/365) and check_contexts.py with data/RQ2_contexts.csv for the 22 comparisons from three reports new to RQ2 (325/364). Each extends the 303/342 analysis separately. T16 is a separate historical scenario. The number of comparisons alone does not identify the analytical set.
