import json, os
import pandas as pd

ROOT = os.path.join(os.path.dirname(__file__), "..")

def test_metadata_counts():
    meta = pd.read_csv(os.path.join(ROOT, "data", "heart_metadata.csv"))
    assert len(meta) == 942
    counts = meta.hardy_scale.value_counts(dropna=False).to_dict()
    assert counts[0.0] == 510 and counts[3.0] == 54 and counts[4.0] == 91
    assert meta.hardy_scale.isna().sum() == 1  # 942 downloaded -> 941 analysed

def test_result_tables_consistent():
    sig = pd.read_csv(os.path.join(ROOT, "results", "significant_genes_primary.csv"))
    assert (sig.padj < 0.05).all() and (sig.log2FoldChange.abs() > 1).all()
    summary = json.load(open(os.path.join(ROOT, "results", "de_summary.json")))
    assert summary["primary_hardy34_vs_12"]["sig_lfc1"] == len(sig)
    ml = json.load(open(os.path.join(ROOT, "results", "ml_metrics.json")))
    assert 0.5 < ml["genes_only"]["oof_auc"] < 1.0
