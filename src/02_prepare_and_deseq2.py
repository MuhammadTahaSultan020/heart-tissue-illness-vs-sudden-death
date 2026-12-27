"""Step 2: differential expression by Hardy scale (PyDESeq2).

Primary contrast: Hardy 3-4 (intermediate/slow death, n=145) vs
Hardy 1-2 (violent / fast natural death, n=286). Hardy 0 ventilator
cases (n=510) are excluded from the primary analysis because they differ
systematically in ischemic time (mean 298 min vs 806-950 min for Hardy
1-4) and death circumstances. A sensitivity analysis repeats the
original Hardy 0-2 vs 3-4 grouping (n=941; 1 of 942 samples has no Hardy
score). Both models adjust for ischemic time, age (bracket midpoint),
sex and heart sub-tissue (left ventricle vs atrial appendage).

Positive log2FoldChange = higher expression in Hardy 3-4 (slow death).
Shrinkage uses the same coefficient as the contrast; sign agreement
between shrunk and unshrunk LFCs is checked and reported.
"""
import json, os, sys
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(__file__))
from common import load_metadata, load_read_counts, load_annotation
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

RESULTS = os.path.join(os.path.dirname(__file__), "..", "results")

def run_de(name, meta, read_counts, ann):
    rc = read_counts[meta.external_id]
    keep = (rc >= 10).sum(axis=1) >= int(0.50 * rc.shape[1])
    rc = rc[keep]
    print(f"{name}: n={len(meta)} {meta.group.value_counts().to_dict()} genes tested={rc.shape[0]}")
    md = meta.set_index("external_id")[["group", "ischemic", "age", "sex", "tissue"]]
    dds = DeseqDataSet(counts=rc.T, metadata=md,
                       design='~ischemic + age + sex + tissue + C(group, contr.treatment(base="fast"))',
                       refit_cooks=True, quiet=True)
    dds.deseq2()
    stat = DeseqStats(dds, contrast=["group", "slow", "fast"], quiet=True)
    stat.summary()
    unshrunk = stat.results_df["log2FoldChange"].copy()
    coeff = [c for c in dds.varm["LFC"].columns if c.endswith("[T.slow]")][0]
    stat.lfc_shrink(coeff=coeff)
    res = stat.results_df.copy()
    res["log2FoldChange_unshrunk"] = unshrunk
    res["gene_name"] = [ann.get(i, (None, None))[0] for i in res.index]
    res["gene_type"] = [ann.get(i, (None, None))[1] for i in res.index]
    res = res.sort_values("padj")
    both = res.dropna(subset=["log2FoldChange", "log2FoldChange_unshrunk"])
    agree = float((np.sign(both.log2FoldChange) == np.sign(both.log2FoldChange_unshrunk)).mean())
    sig = res[(res.padj < 0.05) & (res.log2FoldChange.abs() > 1)]
    os.makedirs(RESULTS, exist_ok=True)
    res.round(6).to_csv(os.path.join(RESULTS, f"de_{name}_all_genes.csv"))
    sig.round(6).to_csv(os.path.join(RESULTS, f"significant_genes_{name}.csv"))
    summary = {"n": int(len(meta)), "groups": meta.group.value_counts().to_dict(),
               "genes_tested": int(rc.shape[0]), "padj05": int((res.padj < 0.05).sum()),
               "sig_lfc1": int(len(sig)), "up_in_slow": int((sig.log2FoldChange > 0).sum()),
               "down_in_slow": int((sig.log2FoldChange < 0).sum()), "sign_agreement": agree}
    print(json.dumps(summary, indent=2))
    return summary

def main():
    meta = load_metadata()
    read_counts = load_read_counts(meta)
    ann = load_annotation()
    m = meta.dropna(subset=["hardy"]).copy()
    print(f"{len(meta)} samples downloaded, {len(m)} with a Hardy score")
    m["group"] = np.where(m.hardy >= 3, "slow", "fast")
    out = {}
    out["primary_hardy34_vs_12"] = run_de("primary", m[m.hardy >= 1], read_counts, ann)
    out["sensitivity_hardy34_vs_012"] = run_de("sensitivity", m, read_counts, ann)
    with open(os.path.join(RESULTS, "de_summary.json"), "w") as fh:
        json.dump(out, fh, indent=2)

if __name__ == "__main__":
    main()
