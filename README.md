# Sickle cell HbF GWAS reproduction

A Python workflow and Streamlit dashboard for checking the supplementary results of Rampersaud et al. (2021). The dashboard lets readers compare the two HbF GWAS tables, inspect variants in Manhattan plots, and search the published candidate pain SNP list.

## Run locally

From the repository root, with Python 3.10 or later:

    python3 -m venv .venv
    .venv/bin/python -m pip install -r reproduction/requirements.txt
    .venv/bin/python reproduction/analyze.py
    .venv/bin/python -m streamlit run reproduction/dashboard.py

Open [localhost:8501](http://localhost:8501). The batch analysis rebuilds the CSVs and plots from the three original Excel supplements. The committed outputs also let you start the dashboard directly after installing dependencies.

## Explore the results

1. **Reproduction summary** shows the leading associations, counts, and Manhattan plots.
2. **GWAS explorer** filters by analysis, chromosome, SNP ID, gene, and statistical significance. The filtered table is downloadable.
3. **Candidate pain variants** searches 122 unique SNP IDs and their published annotations and references.

The [user guide](user-guide.pdf) includes a worked example, expected output, and troubleshooting. The [static report](reproduction/meeting_report.html) can be opened locally without running Streamlit.

| Published analysis | Valid p-values | Rows with p < 5 × 10⁻⁸ |
| --- | ---: | ---: |
| Unconditional, unadjusted for transfusion | 4,000 | 29 |
| Unconditional, adjusted for transfusion | 3,301 | 30 |
| Conditional on seven selected variants | 4,000 | 59 |

Counts are variant rows. The association plots cover the supplied workbook entries. Supplemental Table 3 is labeled conditional here following the supplemental methods, which describe the seven-variant adjustment.

## Project files

| Path | Purpose |
| --- | --- |
| Original XLSX supplements in the repository root | Published HbF association summaries and candidate pain SNP list |
| [reproduction/reproduce.py](reproduction/reproduce.py) | Extracts and verifies the three workbook tables |
| [reproduction/analyze.py](reproduction/analyze.py) | Counts, ranks, plots, and exports reported associations |
| [reproduction/dashboard.py](reproduction/dashboard.py) | Streamlit app entry point |
| [reproduction/benchmark_summary.csv](reproduction/benchmark_summary.csv) | Benchmark counts and leading variants |
| [reproduction/significant_variants.csv](reproduction/significant_variants.csv) | Passing rows tagged by analysis |

## Deploy on Streamlit Community Cloud

Select this repository, branch **main**, and app path **reproduction/dashboard.py**. Dependencies are listed in **reproduction/requirements.txt**. The app reads the committed summary outputs.

## Scope and source

These files support verification of the published summary-table results. Refitting the original GWAS, computing individual polygenic scores, or rerunning the longitudinal pain models requires linked participant-level genotypes, phenotypes, and covariates.

Rampersaud E, Kang G, Palmer LE, et al. *A polygenic score for acute vaso-occlusive pain in pediatric sickle cell disease*. Blood Advances. 2021;5(14):2839–2851. [Article and supplementary material](https://doi.org/10.1182/bloodadvances.2021004634).
