# Heart Tissue Gene Expression: Illness vs. Sudden Death

**Author:** Muhammad Taha Sultan — BS Bioinformatics, Quaid-i-Azam University, Islamabad  
[Website](https://muhammadtahasultan020.github.io) · [GitHub profile](https://github.com/MuhammadTahaSultan020)


A real RNA-seq differential expression + machine learning project looking at whether gene expression in human heart tissue differs between people who died after a period of illness versus those who died suddenly or from causes unrelated to prolonged illness.

## Why I built this

I wanted a real project combining wet-lab-style data (RNA-seq) with machine learning, using real public data rather than a toy dataset. I originally looked at a few different disease areas (COVID severity, liver cancer, long-COVID) but kept hitting real problems either the topic felt overdone, or the datasets turned out to be microarray or already-normalized data instead of raw counts, which doesn't work for proper differential expression analysis.

I ended up using GTEx heart tissue data instead. GTEx isn't a disease study it's a large reference dataset of tissue samples from deceased donors — but it comes with a real, useful clinical variable: the **Hardy Scale**, which classifies the circumstances of each donor's death (from sudden/violent death to prolonged death after illness). This turned out to be a genuinely usable, published-precedent way to study illness-related biological signatures in heart tissue.

## What I actually did

1. **Pulled real data** — 942 real human heart tissue RNA-seq samples from GTEx, via the `recount3` R package.
2. **Grouped samples** by Hardy Scale: Hardy 0–2 (796 samples: ventilator, violent/fast, or fast natural death) vs. Hardy 3–4 (145 samples: intermediate or slow death). One of the 942 downloaded samples had no Hardy score and was excluded, leaving 941 analysed. These are death-circumstance groups, not a clean healthy-versus-ill comparison — 510 samples in the Hardy 0–2 group were ventilator cases (Hardy 0).
3. **Ran differential expression analysis** (DESeq2/PyDESeq2) to find genes that differ between the two groups.
4. **Found and fixed a real confound** ischemic time (how long after death the tissue was collected) differed systematically between my two groups, and was inflating the results. I added it as a covariate in the model to correct for it.
5. **Found and fixed a real data artifact** — some "significant" genes were actually just noise from a handful of outlier samples, caused by a gene filter that was too permissive. Tightened the filter and reran.
6. **Applied LFC shrinkage** to correct unstable, biologically implausible fold-change estimates (I noticed some genes showing fold-changes of a million-fold or more, which isn't real biology).
7. **Mapped the final gene list to real gene names** and checked whether the results made biological sense.
8. **Built a machine learning classifier** to test whether these genes could actually predict which group a sample belonged to.

## What I found

After all the corrections above, I ended up with **305 genes** that were both statistically significant and showed a real, meaningful effect size — not just noise.

Looking at what these genes actually are, a real pattern showed up: many of them are involved in **immune/inflammatory activity** (like CSF3R, LILRB3, ARG1) or are directly related to **hypoxia**  low oxygen  response (HILPDA is literally named for being hypoxia-inducible). That makes real biological sense: someone who dies after a prolonged illness plausibly has ongoing immune activity and periods of reduced oxygen delivery that someone who dies suddenly wouldn't have.

For the machine learning part, I compared three logistic-regression variants. Because the 305 genes were selected using all 941 samples before the train/test split, the test ROC-AUC values below are optimistic and should be treated as exploratory rather than unbiased estimates of predictive performance. Age also differed between groups and was not adjusted for; only ischemic time was. In the current significant-gene files, the shrunk log2FoldChange sign corresponds to sudden_healthy relative to post_illness while the Wald statistic follows the opposite contrast, so negative LFC indicates higher expression in the Hardy 3–4 group — do not interpret the sign from the contrast label alone. I built three models and got an honest, interesting result: there's a real trade-off between how well a model predicts the outcome and how well its important genes line up with the genes I'd already found meaningful biologically. My best-performing model (ROC-AUC 0.91) didn't rely heavily on the same genes that showed up as most biologically interpretable, while a version restricted to only the most biologically-grounded genes performed noticeably worse (ROC-AUC 0.83). I think this is a genuinely honest finding worth reporting rather than something to hide — the "best" model and the "most interpretable" model aren't always the same thing.

## Important limitations, stated plainly

- This is **not** a clinical diagnostic tool and doesn't prove causation.
- "Post-illness death" is a proxy based on death circumstances, not a specific disease diagnosis.
- The dataset, while real and substantial (941 samples), is still an observational comparison, not a controlled clinical study.

## How to run it

```bash
# R environment (data acquisition)
Rscript src/01_fetch_data.R

# Python environment (analysis)
conda env create -f environment_R.yml
conda activate cardio-rnaseq
Rscript src/01_fetch_data.R
conda env create -f environment_ml.yml
conda activate cardio-ml
python src/02_prepare_and_deseq2.py
python src/03_ml_classifier.py
```

See `environment_R.yml` and `environment_ml.yml` for the exact package setup.

## Tools used

R, recount3, PyDESeq2, scikit-learn, pandas, pybiomart

## Repository structure

```text
src/01_fetch_data.R          GTEx heart-tissue data acquisition via recount3
src/02_prepare_and_deseq2.py Sample grouping, DESeq2 analysis, confound correction
src/03_ml_classifier.py      Machine-learning classifiers and evaluation
data/                        Sample metadata and train/test labels
results/                     Significant genes, volcano plots, DESeq2 logs
environment_R.yml            R environment
environment_ml.yml           Python/ML environment
```

## What I'd do differently / what's next

- Try a non-linear model (random forest, gradient boosting) to see if the performance/interpretability trade-off holds
- Look more carefully at the genes where the ML model and the DE analysis disagreed
- Cross-check the specific gene findings against published cardiovascular transcriptomics literature

---

Part of the bioinformatics portfolio of **Muhammad Taha Sultan** (BS Bioinformatics, Quaid-i-Azam University, Islamabad). More projects: [https://muhammadtahasultan020.github.io](https://muhammadtahasultan020.github.io) · [github.com/MuhammadTahaSultan020](https://github.com/MuhammadTahaSultan020)
