"""Shared data loading for the GTEx heart Hardy-scale analysis.

Downloads the recount3 GTEx HEART gene-level coverage sums and metadata
directly from the recount3 open-data bucket (the same files the recount3
R package reads), converts coverage sums to approximate read counts, and
caches the result under data/raw/ (gitignored).
"""
import gzip, os, re, urllib.request
import numpy as np
import pandas as pd

ROOT = "https://recount-opendata.s3.amazonaws.com/recount3/release"
FILES = {
    "gene_sums": f"{ROOT}/human/data_sources/gtex/gene_sums/RT/HEART/gtex.gene_sums.HEART.G026.gz",
    "gtex_meta": f"{ROOT}/human/data_sources/gtex/metadata/RT/HEART/gtex.gtex.HEART.MD.gz",
    "recount_qc": f"{ROOT}/human/data_sources/gtex/metadata/RT/HEART/gtex.recount_qc.HEART.MD.gz",
    "gtf": f"{ROOT}/human/annotations/gene_sums/human.gene_sums.G026.gtf.gz",
}
RAW = os.path.join(os.path.dirname(__file__), "..", "data", "raw")
AGE_MID = {"20-29": 25, "30-39": 35, "40-49": 45, "50-59": 55, "60-69": 65, "70-79": 75}

def download(name):
    os.makedirs(RAW, exist_ok=True)
    path = os.path.join(RAW, os.path.basename(FILES[name]))
    if not os.path.exists(path):
        print(f"Downloading {FILES[name]}")
        urllib.request.urlretrieve(FILES[name], path)
    return path

def load_metadata():
    gtex = pd.read_csv(download("gtex_meta"), sep="\t", low_memory=False)
    qc = pd.read_csv(download("recount_qc"), sep="\t", low_memory=False)
    meta = gtex[["external_id", "DTHHRDY", "SMTSISCH", "AGE", "SEX", "SMTSD", "SMRIN"]].merge(
        qc[["external_id", "star.average_mapped_length"]], on="external_id")
    meta = meta.rename(columns={"DTHHRDY": "hardy", "SMTSISCH": "ischemic_min",
                                "AGE": "age_bracket", "SEX": "sex_code", "SMTSD": "tissue_subtype"})
    meta["age_mid"] = meta["age_bracket"].map(AGE_MID)
    meta["sex"] = meta["sex_code"].map({1: "male", 2: "female"})
    meta["tissue"] = meta["tissue_subtype"].str.replace("Heart - ", "", regex=False).str.replace(" ", "", regex=False)
    for src, dst in [("ischemic_min", "ischemic"), ("age_mid", "age")]:
        meta[dst] = (meta[src] - meta[src].mean()) / meta[src].std()
    return meta

def load_read_counts(meta):
    """Coverage sums / average mapped read length = approximate read counts.

    recount3 gene_sums are base-pair coverage sums, NOT read counts: a read
    of length L inside a gene adds ~L. Dividing by each sample's average
    mapped length (recount_qc) puts counts on read scale, as
    recount3::compute_read_counts() does in R.
    """
    cache = os.path.join(RAW, "read_counts.pkl")
    if os.path.exists(cache):
        return pd.read_pickle(cache)
    counts = pd.read_csv(download("gene_sums"), sep="\t", comment="#", index_col=0).astype(np.float32)
    lens = meta.set_index("external_id")["star.average_mapped_length"]
    read_counts = (counts[lens.index] / lens.values).round().astype(np.int32)
    read_counts.to_pickle(cache)
    return read_counts

def load_annotation():
    ann = {}
    with gzip.open(download("gtf"), "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attrs = dict(re.findall(r'(\w+) "([^"]*)"', parts[8]))
            ann[attrs.get("gene_id")] = (attrs.get("gene_name"), attrs.get("gene_type"))
    return ann
