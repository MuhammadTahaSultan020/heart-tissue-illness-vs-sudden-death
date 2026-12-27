# Heart Tissue Gene Expression by Hardy Scale

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020) · [ORCID](https://orcid.org/0009-0004-8849-6334)

[![CI](https://github.com/MuhammadTahaSultan020/heart-tissue-illness-vs-sudden-death/actions/workflows/ci.yml/badge.svg)](https://github.com/MuhammadTahaSultan020/heart-tissue-illness-vs-sudden-death/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)

Does gene expression in human heart tissue differ between donors who died
slowly after illness and donors who died quickly? This project tests that
with GTEx heart RNA-seq (via recount3), using the **Hardy scale** of death
circumstances, careful confounder adjustment, and a leakage-free
nested-cross-validation classifier.

## Hardy scale groups

| Hardy | Circumstances | n | Mean ischemic time |
|---|---|---:|---:|
| 0 | Ventilator case | 510 | 298 min |
| 1 | Violent / fast death | 41 | 950 min |
| 2 | Fast natural death | 245 | 911 min |
| 3 | Intermediate death | 54 | 806 min |
| 4 | Slow death | 91 | 834 min |

942 samples were downloaded; **1 sample has no Hardy score, leaving 941**
with a recorded category. Hardy 0 ventilator cases are the majority and
differ systematically from every other group (ischemic time, death
circumstances), so they are **excluded from the primary analysis** and
only included in a sensitivity analysis.

- **Primary:** Hardy 3–4 (slow/intermediate, n=145) vs Hardy 1–2 (fast, n=286)
- **Sensitivity:** Hardy 3–4 (n=145) vs Hardy 0–2 (n=796), the original grouping

![Covariate balance by Hardy scale](results/covariate_balance.png)

## Methods in brief

- **Counts:** recount3 GTEx HEART gene-level data. recount3 `gene_sums`
  are base-pair **coverage sums, not read counts**; they are divided by
  each sample's average mapped read length to put them on read scale
  (median library ≈ 40.0M reads, vs ≈ 6.02B coverage units unscaled).
  An earlier version of this project fed coverage sums into DESeq2 and
  grouped Hardy 0–2 as "sudden/healthy"; both are fixed here.
- **Differential expression:** PyDESeq2, genes with ≥10 read counts in
  ≥50% of samples, design `~ ischemic time + age + sex + heart sub-tissue
  + group`. Age is the GTEx bracket midpoint; sub-tissue is left
  ventricle (n=492) vs atrial appendage (n=450). Positive
  log2FoldChange = higher in Hardy 3–4. LFC shrinkage uses the same
  coefficient as the contrast (shrunk vs unshrunk sign agreement: 100%
  primary, >99.99% sensitivity).
- **Machine learning:** logistic regression on log-normalised counts with
  **nested cross-validation** — gene selection (top-k by |t|) and tuning
  of k and C happen inside the folds. A covariates-only baseline is
  reported for comparison. Metrics are saved in `results/ml_metrics.json`.

## Results

| Analysis | Genes tested | padj < 0.05 | padj < 0.05 and \|shrunk LFC\| > 1 |
|---|---:|---:|---:|
| Primary (3–4 vs 1–2) | 21,185 | 11,932 | **220** (122 up, 98 down in slow death) |
| Sensitivity (3–4 vs 0–2) | 21,193 | 13,146 | **102** (69 up, 33 down) |

73 of the significant genes are shared between the two analyses. The
many small-effect padj-significant genes are a reminder that with
hundreds of samples, statistical significance alone is not biological
importance — hence the effect-size threshold.

Top primary genes include inflammatory/immune genes higher in slow
death (RARRES1, SIGLEC10, CHI3L1, IL1R2, CD163, SERPINA3, PLA2G2A) and
genes lower in slow death such as NREP, FNDC1 and SCN4B. Full annotated
tables: [`results/de_primary_all_genes.csv`](results/de_primary_all_genes.csv),
[`results/significant_genes_primary.csv`](results/significant_genes_primary.csv).

![Volcano plot, primary analysis](results/volcano_primary.png)
![Largest-effect significant genes](results/top_genes.png)
![PCA of log-normalised counts](results/pca.png)

### Nested-CV classification (Hardy 3–4 vs 1–2)

| Features | Out-of-fold AUC | Fold AUC mean ± SD | Balanced accuracy |
|---|---:|---:|---:|
| Genes only | **0.897** | 0.911 ± 0.025 | 0.828 |
| Genes + covariates | 0.888 | 0.906 ± 0.028 | 0.833 |
| Covariates only | 0.630 | — | 0.601 |

Expression carries real signal about death circumstances beyond age,
sex, ischemic time and sub-tissue — but this is an observational
association in post-mortem tissue, not a diagnostic or causal claim.

![Nested-CV ROC](results/roc_nested_cv.png)

## Limitations, stated plainly

- Hardy category is a proxy for death circumstances, not a disease
  diagnosis; "slow death" mixes many underlying conditions.
- GTEx is observational and post-mortem; ischemic time, agonal state
  and cause of death can all leave expression signatures.
- Age is only available in brackets; residual confounding is possible.
- Read counts are approximated from coverage sums (recount3), not
  counted directly from alignments.

## How to run

```bash
pip install -r requirements.txt        # pinned versions used for the results above
python src/02_prepare_and_deseq2.py    # downloads recount3 data to data/raw/, runs DE
python src/03_ml_classifier.py         # nested-CV classifier, writes results/ml_metrics.json
python src/04_annotate_and_plot.py     # volcano / top genes / covariate figures
```

Optional R route for data acquisition (recount3 pinned in
`environment_R.yml`):

```bash
conda env create -f environment_R.yml
conda activate cardio-rnaseq
Rscript src/01_fetch_data.R            # exports read-scale counts + sessionInfo
```

Smoke tests: `python -m pytest tests/ -q`

## Repository structure

```text
src/common.py                  recount3 download, read-count conversion, annotation
src/01_fetch_data.R            optional R/recount3 acquisition (read-scale counts)
src/02_prepare_and_deseq2.py   primary + sensitivity differential expression
src/03_ml_classifier.py        nested-CV classifier + covariates baseline
src/04_annotate_and_plot.py    figures from result tables
data/heart_metadata.csv        942 samples: Hardy, ischemic time, age, sex, sub-tissue, RIN
results/                       DE tables, metrics JSON, figures
tests/test_smoke.py            metadata/result consistency tests (run in CI)
requirements.txt               pinned Python dependencies
environment_ml.yml             conda equivalent
environment_R.yml              pinned R + recount3 (bioconductor-recount3 1.16.0)
```

## Citation

See [`CITATION.cff`](CITATION.cff). Data: GTEx via recount3
(Collado-Torres et al., *Nature Biotechnology* 2021); GENCODE v26
annotation as distributed by recount3.

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS Bioinformatics, Quaid-i-Azam University, Islamabad). More projects: [https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) · [github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
