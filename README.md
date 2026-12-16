# Disease residues that are found in other mammals: plan, code and outputs

This package accompanies the manuscript "Pathogenic labels in ClinVar are less stable when the disease residue is found in other mammals: a preregistered follow-up with laboratory scores" by Emre Öktem, independent researcher, Bursa, Türkiye.

It contains the registered plan, the registered code and design files, the raw output of the single registered run, the checks made afterwards, and scripts that repeat the analysis from public data.

The results describe groups of variants. They must not be used to reinterpret the result of a single person, and the package gives no list of possibly harmless variants.

## How to repeat the analysis

You need Python 3.12 and about 0.4 GB of free disk space.

```
pip install -r requirements.txt
python download.py
python reproduce.py
```

`download.py` fetches the ClinVar file of 21 December 2025, the TOGA species table and the TOGA alignments of the genes with laboratory scores, and checks that they are identical to the files used in the paper. `reproduce.py` first checks that the plan, the code and the design files are the registered ones. It then fetches the laboratory score sets from MaveDB, runs the registered functions, and compares every line with the stored output. MaveDB allows few requests per minute, so the first run can take about 20 minutes. Later runs use the stored score sets.

Five lines of the output use AlphaMissense, REVEL or gnomAD values. These values belong to third parties and are not in the package. `reproduce.py` skips the five lines and lists them. To include them:

```
python download.py vep
python g01/kod/vep_covariates.py
python reproduce.py
```

The Ensembl service returns the values of its current release. If a value has changed since December 2026, these five lines can differ slightly. The two main tests do not use these values.

The checks that were added after a critical reading of the draft were not planned. They need the older ClinVar files, the single ClinVar submissions and the predictor values (about 1 GB in all):

```
python download.py checks
python g01/kod/vep_covariates.py
python reproduce.py
python -X utf8 checks/critical_reading_checks.py
python -X utf8 checks/who_weakened.py
```

Both scripts write to `new_outputs/`. Compare the files with those of the same name in `reference_outputs/`. `who_weakened.py` also runs without the predictor values.

Versions used: Python 3.12.10, numpy 2.4.3, pandas 2.3.3, scipy 1.17.1, statsmodels 0.15.0 (checks only), requests 2.34.2, Windows 11.

## What is in the package

| Path | Content |
|---|---|
| `g01/onkayit/` | Registered plan, hashes, literature search, log of everything read before registration, simulation output and test run with made-up outcomes. Registration: https://osf.io/ujcxy |
| `g01/kod/` | Registered code |
| `g01/cikti/` | Registered design files: variants, residues in other species, chosen and excluded score sets, variants that were measured (without scores) |
| `reference_outputs/result_real.txt` | Raw output of the registered run |
| `checks/`, `reference_outputs/` | Checks after the analysis and baseline table, with their output. They were not planned. Both scripts run from the package folder; `table1.py` needs the predictor values. `check_after_analysis.py` prints 16 warnings about a rank-deficient matrix; they come from leaving out one gene at a time and do not change the estimates |
| `checks/critical_reading_checks.py`, `checks/who_weakened.py` | Checks added after the critical reading, not planned: comparison at sites that vary, type of baseline label and submitter, laboratory scores, and who weakened the label. Their output is in `reference_outputs/` |
| `figures/` | Figure 1 |
| `data_files.csv` | Address, size and SHA-256 hash of the downloaded files |

## How the design files were made

The design files are in the package, so these steps are needed only to rebuild them. Order: `gen_listesi.py`, `indir.py` (2,994 TOGA files, about 290 MB), `build_variants.py`, `build_exposure.py`, `mavedb_select.py`, `mavedb_qc.py`, `vep_covariates.py`. `python download.py design` fetches the ClinVar files. The scripts also read files that have no fixed address and are not in the package: the TOGA index page, the MaveDB list of score sets, the Gene2Phenotype table of 28 November 2026 and the ClinGen dosage table. This rebuild was not tested from an empty folder.

## Names

Some file and folder names are Turkish: `kod` code, `veri` data, `cikti` output, `onkayit` registration, `indir` download, `paketle` pack. They were not changed because the registration refers to them by name and by hash.

## Use of artificial intelligence

An AI assistant (Claude, Anthropic) proposed the question, designed the analysis, and wrote the plan, the code and the checks. A second AI system (ChatGPT, OpenAI) read an anonymous draft of the manuscript critically, which led to the checks added later. The author chose the question, read a full Turkish translation of the plan before the registration, and approved the registration. Details are in the Declarations of the manuscript.

## Licence

CC BY 4.0, as in the registration. See `LICENSE`. Source data keep their own terms and are not included.
