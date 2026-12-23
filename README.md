# How reliable are component ablations in graph neural networks for brain MRI?

*A review of within-study comparisons*

This repository accompanies the CMPB manuscript. It contains aggregate review data, analytical programs and frozen reference outputs. The central analysis uses 12 temporal-model reports selected after inspection of the data. Of 110 gains in the full configuration, 17 became losses under a different background. The published scores alone cannot separate a component interaction from variation in the estimated scores.

**Contents.** This release contains aggregate data and code only. It excludes author correspondence, full-text papers, access links, individual images and ABIDE predictions. The participant-like predictions in `Synthetic_test.csv` were generated from simulated cases.

## Reproduce the supplied analyses

Use 64-bit CPython 3.12 in a fresh environment. Reproduction was tested on Windows with CPython 3.12.14 and the historical version 3.9.13, each using NumPy 2.0.2 and SciPy 1.13.1. Use the exact pins for the main checks. The following commands assume the current directory is the repository root.

On Windows PowerShell, use the environment interpreter directly. Replace the first command with `py -3.12 -m venv .venv` if you use the Python launcher.

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements.txt
.\.venv\Scripts\python.exe -B -X utf8 verify.py
.\.venv\Scripts\python.exe -B -X utf8 -m unittest discover -s tests -v
```

For a Unix-like shell the corresponding commands are below. Testing was performed on Windows.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B -X utf8 verify.py
.venv/bin/python -B -X utf8 -m unittest discover -s tests -v
```

The checks use only local files after installation. The runner checks manifest coverage and digests, then executes 13 original programs and two additional checks in temporary storage. A successful run prints `PASS | 13 original programs, 9 text comparisons, 22 CSV comparisons, 2 additional programs`. The test suite exercises five failure conditions. No original ZIP files are required.

Text comparisons allow line-ending changes. For CSV files, headers, row order, identifiers, counts, categorical decisions and flags must match. Only designated floating-point fields in three files allow an absolute difference up to 1e−8. See `ROUNDING` in [verify.py](verify.py). A successful run ends with `PASS | 13 original programs` and a scope statement. If an archived file changes, inspect the difference before generating a new release manifest.

### What gets checked

The 22 CSVs include 11 original reference tables and 11 additional regression snapshots in [validation/extraction](validation/extraction). The latter were regenerated from the supplied code and compared across both Python versions. They freeze the values for future checks. The separately written ledger and simulation programs test the underlying quantities independently of those snapshots. The D09 check reproduces a historical comparison across nine reports and 49 criteria. It does not assess unlisted research.

Keep the dotfiles at the repository root, including `.gitattributes` and `.gitignore`. Git line-ending conversion can otherwise change the byte digests. Run optional full-text and imaging procedures separately. Keep external inputs and experimental outputs outside the frozen source and data directories.

## Find an analysis

| Question | Evidence | Result or program |
| --- | --- | --- |
| How were 488 reports linked to the four questions? | D01–D08, D21–D31, D42 | `check_results.py`, `configuration.py` |
| What were the comparison denominators? | D03, D12–D16, D32, D35 | `sensitivity.py`, `robustness.py` |
| Which published scores were reused? | D36–D41, D45 | `alternatives.py`, `reversal_sensitivity.py`, `evidence_check.py` |
| How much do reports affect the estimates? | D35, D38, D43 | `robustness.py`, `configuration.py` |
| How were errors and alternative backgrounds tested? | D36, code inputs in `Reproducibility/data` | `check_contexts.py`, `check_extraction_robustness.py`, `check_S4.py` |
| What assumptions generated simulated reversals? | D44, `checks/Extra_shared_score_noise.csv`, `CMPB_V3/selection_results.csv` | `configuration.py`, `check_supplement.py`, `selection_sensitivity.py` |
| Which ABIDE summaries can be checked? | D18–D20, `data/S6_order_summary_5.csv` | `check_figure_data.py`, `check_supplement.py` |

- [Methods, analysis units and limitations](docs/methods.md)
- [Reference map for the 31 distinct reports in the component, extension and primary fusion sets](docs/reference_map.csv)
- [Review data dictionary](Supplementary_Data/README.md) with 45 core tables and 3 additional CSV files
- [Analysis instructions](Reproducibility/README.md) with optional procedures for local full texts, synthetic controls and ABIDE
- [Independent ledger checks](ledger_checks.py) and [alternative implementations of Models A–C and the strict-maximum analysis](selection_recheck.py)

## Version and scope

The folder layout preserves the supplied `Review_Data_CSN_final.zip` and `Analysis_Code_CSN_final.zip` inputs. All 103 non-README files from those archives are byte-identical. The two directory READMEs were updated for this repository. The name `CMPB_V3` is an archived data folder. Older figure, table and reference numbers in data files, scripts and reference outputs retain their original meanings. Match reports by `screen_id` and DOI. The map leaves the current reference blank for reports absent from the manuscript bibliography.

The aggregate runner does not screen source papers, rerun participant-level imaging experiments, regenerate manuscript artwork, estimate agreement between reviewers or determine whether all eligible evidence was identified. Optional source-based checks require locally authorized inputs. Keep those inputs and any participant-level outputs outside the repository.
