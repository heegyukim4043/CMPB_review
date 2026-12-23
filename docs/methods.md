# Statistical methods and evidence map

## Estimands and units

The six database searches yielded 4,007 records. After consolidation, 2,111 entered screening. Of 655 reports assessed, 159 were excluded and eight remained unresolved. The 488 eligible reports generated 1,952 report–question pairs. The primary synthesis used 1,776 rows for 323 pairs from 260 reports. Some scores occur in several rows or questions.

| Question | Unit and estimate | Interpretation |
| --- | --- | --- |
| RQ1 | Median absolute accuracy difference across 833 comparisons, 2.40 pp | Six comparisons reported common evaluation splits. Three also described a single change. No participant assignments were verified. |
| RQ2 | 303/342 temporal comparisons favored the design, 88.6%. Mean of 51 report fractions, 93.3%. | The temporal amendment added 95 comparisons from five reports after inspection. The comparison does not isolate window order. |
| RQ3 | 50/71 comparisons favored fusion over the better of the two single-modality arms, 70.4%. Mean of 19 report fractions, 88.7%. | The matched subset contributed 44/65. Six additional comparisons favored fusion. B0330 and B1875 contributed 19 of 21 losses. |
| RQ4 | 1/98 reports assessed both perturbation or fidelity and resampling or repeated fitting. | A response to perturbation and overlap of selected regions across fits answer different questions. |

The pooled proportion divides total gains by total comparisons. The equally weighted summary averages the within-report proportions. Each answers a different question. D35 contains six baselines and 387 omissions. D43 resamples reports or assumed groups, keeping all rows in each selected unit together. It contains Monte Carlo and exact summaries. The exact pooled RQ3 range is 52.0–97.9%. The ranges reflect the mix of reports. They cannot quantify unobserved within-study variability or eliminate cohort overlap.

## Component contrasts

The exploratory temporal analysis covers 12 reports. At fixed task and background, define `d1 = y11 − y01` and `d0 = y10 − y00` in percentage points. The signed difference in differences is `I = d1 − d0`. A reversal requires `d1 > 0` and `d0 < 0`. Ties in the alternative remain in the denominator. The original 17/110 reversals came from five reports. Nine came from B1616. Omitting it leaves 8/80. Requiring a gain above 1 pp and a loss below −1 pp leaves 8/110 with the original denominator.

- 452 score uses map to 312 cells keyed by report, location, task and source row. The 113 contrasts use 105 distinct four-cell sets, including eight with both target orientations. The fully enabled score appears at 55 distinct cell locations.
- A family holds the report, task, target and full comparison fixed. There are 63 families overall, 61 with a positive full difference and 49 with two alternatives. In 15 of the latter, the alternatives had opposite signs.
- The mean signed difference in differences was 1.32 pp per contrast. After averaging within families and grouping, the means were 1.19 pp across reports, 0.79 pp across assumed research groups and 0.89 pp across data sources. Two-sided sign-flip probabilities were 0.0142, 0.1094 and 0.0625. These calculations assume independent, sign-symmetric group means under the null. They address a signed average. Individual reversals have no corresponding paired tests from these summaries.
- D45 adds 16 inter-window contrasts from B0634. The optional B0660 analysis counts two temporal masking contrasts. Their respective extensions yield 17/126 and 18/112. Including both yields 18/128. The spatial orientation of B0660 is a separate sensitivity analysis.

## Error simulations

The grid of assumed score SDs is 0.25, 0.50, 0.75, 1, 1.5, 2 and 3 pp. Each draw recalculates its own denominator. The summary is the mean of draw-specific reversal proportions. Each SD uses common random numbers within a simulation series. SDs represent assumptions.

| Analysis | Fitted means and errors | Draws per SD | Mean at 2 pp |
| --- | --- | ---: | ---: |
| D44, Model A | Separate additive fits and independent entries | 2,000 | 15.8% |
| Shared-score file, A | Same model with a longer run | 20,000 | 15.79% |
| Shared-score file, B | Separate fits with common errors for each reused score | 20,000 | 15.80% |
| Shared-score file, C | One joint additive projection with one error per distinct score | 20,000 | 16.91% |
| Selection file, C | Fixed labels, positive full difference | 20,000 | 16.87% |
| Selection file, C | Fixed labels, full score strictly higher than the other three | 20,000 | 16.93% |

The shared-score series uses seed 20261221 and the selection series uses 20261222. At 2 pp, the strict-maximum denominator averaged 78.33 of 113 contrasts. The observed denominator was 109. The simulated conditional proportion can resemble the observed proportion while the frequency of maxima differs. The models use unbounded Gaussian errors. They do not estimate the true noise distribution, reproduce the original tuning process or establish a latent interaction.

The selection program projects 312 values onto the null space of a matrix with 113 rows and rank 105. The additional `selection_recheck.py` constructs an orthonormal basis for the row space and subtracts that projection. It checks all 14 archived rows with the same random stream. It also counts draws matching or exceeding the observed number of strict maxima. This descriptive diagnostic was added during verification. It is not a calibrated p-value.

## Limits of verification

The D42 screen was refined using the 12 known examples. It flagged 287/488 reports, including all 12. Only nine of 201 unflagged reports were targeted for the supplementary check. Screening flags cannot establish sensitivity or complete retrieval.

D07 records 25 AI-assisted assessments pending independent review. The review-status fields in D06, D07, D21 and D24 contain 20, 25, five and six pending records, respectively. Three IDs overlap between D06 and D21, leaving 53 unique records. D24 separately records a lack of independent adjudication for B1634. D23 classifies the combined 54 records as 42 excluded, eight unresolved and four eligible. These flags describe the archived process. They do not identify 54 errors or 54 eligible reports. D27–D34 also contain follow-up flags at other units of analysis and should be assessed separately.

All 1,318 quantitative RQ1–RQ3 rows satisfy arithmetic checks, and 1,298 have links across the corresponding ledgers. The source reconciliation of 206 purposively selected comparisons led to four corrections, one affecting the sign. The sample cannot identify a population transcription-error rate. Perturbing one source score by up to 0.5 pp across every use gives 16–18 reversals. Paired uncertainties require the relevant covariances or paired participant-level records.

For manuscript identifiers, see [reference_map.csv](reference_map.csv). D37 and the S7b source index retain older numbers. The current Figure 1 shows selection, Figure 2 the Zhu example and Figure 3 the reversals and D44 simulation. The current supplementary Table S1 is in section S3.

## Additional verification

For each locally fitted four-score set, the fitted additive component slope equals the arithmetic mean of the two observed slopes. The verification code uses this identity for A and B. It uses a row-space basis for the joint C fit, preserving the published random-number streams. It checks all 21 model-by-SD rows and all 14 selection rows, including the archived quantiles. Agreement checks the computation under those assumptions. No independent experimental observations are added.

D09 covers nine earlier reviews and benchmarks. Counting direct coverage only yields 18 criteria shared with earlier work, one identified only in the earlier work, 22 only in this review, and eight in neither. The summary depends on the criteria, reports and ratings in D09. It cannot establish a priority claim across the literature.
