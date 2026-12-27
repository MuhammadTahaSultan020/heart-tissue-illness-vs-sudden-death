"""Step 4: figures from the committed result tables.

Gene annotation (GENCODE v26 gene name/type) is already merged into the
DE tables by step 2; this script draws the volcano plot, largest-effect
genes, covariate balance by Hardy scale, PCA and nested-CV ROC.
PCA/ROC need the count matrix, so they are skipped with a message if
data/raw has not been downloaded yet.
"""
import os, sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(__file__))
ROOT = os.path.join(os.path.dirname(__file__), "..")
RESULTS = os.path.join(ROOT, "results")

def volcano_and_top():
    df = pd.read_csv(os.path.join(RESULTS, "de_primary_all_genes.csv"), index_col=0)
    sig = (df.padj < 0.05) & (df.log2FoldChange.abs() > 1)
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.scatter(df.log2FoldChange, -np.log10(df.padj.clip(lower=1e-300)), s=4, c="grey", alpha=.4, label="tested")
    ax.scatter(df.loc[sig].log2FoldChange, -np.log10(df.loc[sig].padj.clip(lower=1e-300)),
               s=14, c="crimson", alpha=.8, label=f"padj<0.05, |LFC|>1 (n={int(sig.sum())})")
    for _, r in df[sig].nsmallest(8, "padj").iterrows():
        ax.annotate(r.gene_name, (r.log2FoldChange, -np.log10(max(r.padj, 1e-300))), fontsize=8)
    for x in (1, -1):
        ax.axvline(x, ls="--", c="k", lw=.8)
    ax.axhline(-np.log10(.05), ls="--", c="k", lw=.8)
    ax.set_xlabel("Shrunk log2 fold change (Hardy 3-4 slow vs Hardy 1-2 fast death)")
    ax.set_ylabel("-log10 adjusted p-value")
    ax.set_title("GTEx heart: slow vs fast death (primary)")
    ax.legend(); plt.tight_layout(); plt.savefig(os.path.join(RESULTS, "volcano_primary.png"), dpi=180); plt.close()
    prim = df[sig]
    top = pd.concat([prim.nlargest(10, "log2FoldChange"), prim.nsmallest(10, "log2FoldChange")]).sort_values("log2FoldChange")
    fig, ax = plt.subplots(figsize=(8, 6))
    ax.barh(top.gene_name, top.log2FoldChange, color=np.where(top.log2FoldChange > 0, "crimson", "steelblue"))
    ax.set_xlabel("Shrunk log2 fold change (slow vs fast death)")
    ax.set_title("Largest-effect significant genes (primary)")
    plt.tight_layout(); plt.savefig(os.path.join(RESULTS, "top_genes.png"), dpi=180); plt.close()

def covariate_balance():
    meta = pd.read_csv(os.path.join(ROOT, "data", "heart_metadata.csv"))
    age_mid = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}
    meta["age_mid"] = meta.age_bracket.map(age_mid)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.6))
    for ax, col, title in zip(axes, ["ischemic_time_min", "age_mid", "rin"],
                              ["Ischemic time (min)", "Age midpoint (years)", "RNA integrity (RIN)"]):
        data = [meta[meta.hardy_scale == h][col].dropna() for h in [0, 1, 2, 3, 4]]
        ax.boxplot(data, tick_labels=["0\nventilator", "1", "2", "3", "4"])
        ax.set_title(title); ax.set_xlabel("Hardy scale")
    plt.tight_layout(); plt.savefig(os.path.join(RESULTS, "covariate_balance.png"), dpi=180); plt.close()

if __name__ == "__main__":
    volcano_and_top(); covariate_balance()
    print("Wrote volcano_primary.png, top_genes.png, covariate_balance.png")
    print("PCA and ROC figures are produced during the full pipeline run (steps 2-3 data).")
