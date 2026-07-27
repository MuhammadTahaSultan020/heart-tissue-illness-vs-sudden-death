"""
Step 2: R -> Python handoff, gene filtering, and DESeq2 differential expression.
Includes the real fixes discovered during this project:
  - Confound correction for ischemic time
  - Strict gene filtering (>=10 counts in >=50% of samples) to avoid outlier-driven genes
  - LFC shrinkage to correct unstable fold-change estimates
Requires the 'cardio-ml' conda environment (see README for setup).
"""
import pandas as pd
import numpy as np
import time
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

print(f"[{time.strftime('%H:%M:%S')}] Loading raw counts and metadata...", flush=True)
counts = pd.read_csv("data/heart_counts.csv", index_col=0).T  # genes x samples -> samples x genes
meta = pd.read_csv("data/heart_metadata.csv")
meta = meta.dropna(subset=["gtex.dthhrdy"])
meta["group"] = meta["gtex.dthhrdy"].apply(lambda x: "sudden_healthy" if x in [0, 1, 2] else "post_illness")
meta["ischemic_time_scaled"] = (meta["gtex.smtsisch"] - meta["gtex.smtsisch"].mean()) / meta["gtex.smtsisch"].std()
meta = meta.set_index("external_id")

counts = counts.loc[meta.index]
assert (counts.index == meta.index).all(), "Sample misalignment detected!"

print(f"[{time.strftime('%H:%M:%S')}] Applying strict gene filter (>=10 counts in >=50% of samples)...", flush=True)
min_samples = int(0.50 * counts.shape[0])
keep = (counts >= 10).sum(axis=0) >= min_samples
counts_filtered = counts.loc[:, keep].round().astype(int)
print(f"Genes after filtering: {counts_filtered.shape[1]} (from {counts.shape[1]})", flush=True)

print(f"[{time.strftime('%H:%M:%S')}] Building DeseqDataSet (design: ~ischemic_time_scaled + group)...", flush=True)
dds = DeseqDataSet(counts=counts_filtered, metadata=meta, design="~ischemic_time_scaled + group", refit_cooks=True)

print(f"[{time.strftime('%H:%M:%S')}] Running deseq2()...", flush=True)
dds.deseq2()

stat_res = DeseqStats(dds, contrast=["group", "post_illness", "sudden_healthy"])
stat_res.summary()

print(f"[{time.strftime('%H:%M:%S')}] Applying LFC shrinkage...", flush=True)
stat_res.lfc_shrink(coeff="group[T.sudden_healthy]")

results = stat_res.results_df
results.to_csv("results/deseq2_results_shrunk.csv")

sig_final = results.dropna(subset=["padj"])
sig_final = sig_final[(sig_final["padj"] < 0.05) & (sig_final["log2FoldChange"].abs() > 1)]
sig_final.to_csv("results/significant_genes_FINAL_v2.csv")

print(f"[{time.strftime('%H:%M:%S')}] DONE. Final significant genes: {len(sig_final)}", flush=True)
