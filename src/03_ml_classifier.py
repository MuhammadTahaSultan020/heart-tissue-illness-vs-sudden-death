"""Step 3: leakage-free nested-CV classifier (Hardy 3-4 vs 1-2).

Feature selection (top-k genes by |t-statistic| on log-normalised counts)
and hyperparameter tuning (k, C) happen inside the cross-validation
folds, so the out-of-fold AUC is an honest estimate. A covariates-only
model (ischemic time, age, sex, sub-tissue) is reported as a baseline.
Metrics are saved to results/ml_metrics.json.
"""
import json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from common import load_metadata, load_read_counts
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, balanced_accuracy_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler

RESULTS = os.path.join(os.path.dirname(__file__), "..", "results")

def t_rank(X, y):
    a, b = X[y == 1], X[y == 0]
    t = (a.mean(0) - b.mean(0)) / np.sqrt(a.var(0, ddof=1) / len(a) + b.var(0, ddof=1) / len(b) + 1e-12)
    return np.argsort(-np.abs(t))

def fit_pred(Xtr, ytr, Xte, k, C, cov_tr=None, cov_te=None):
    rank = t_rank(Xtr, ytr)[:k]
    scaler = StandardScaler().fit(Xtr[:, rank])
    A, B = scaler.transform(Xtr[:, rank]), scaler.transform(Xte[:, rank])
    if cov_tr is not None:
        cs = StandardScaler().fit(cov_tr)
        A = np.hstack([A, cs.transform(cov_tr)]); B = np.hstack([B, cs.transform(cov_te)])
    clf = LogisticRegression(C=C, max_iter=1000, class_weight="balanced").fit(A, ytr)
    return clf.predict_proba(B)[:, 1]

def nested(X, y, cov=None, seed=42):
    outer = StratifiedKFold(5, shuffle=True, random_state=seed)
    oof = np.zeros(len(y)); chosen = []
    for tr, te in outer.split(X, y):
        inner = StratifiedKFold(3, shuffle=True, random_state=seed)
        best = None
        for k in [50, 200, 500]:
            for C in [0.01, 0.1, 1.0]:
                aucs = [roc_auc_score(y[tr][ite], fit_pred(
                    X[tr][itr], y[tr][itr], X[tr][ite], k, C,
                    cov[tr][itr] if cov is not None else None,
                    cov[tr][ite] if cov is not None else None))
                    for itr, ite in inner.split(X[tr], y[tr])]
                if best is None or np.mean(aucs) > best[0]:
                    best = (float(np.mean(aucs)), k, C)
        _, k, C = best
        chosen.append({"k": k, "C": C, "inner_auc": best[0]})
        oof[te] = fit_pred(X[tr], y[tr], X[te], k, C,
                           cov[tr] if cov is not None else None,
                           cov[te] if cov is not None else None)
    fold_aucs = [float(roc_auc_score(y[te], oof[te])) for _, te in outer.split(X, y)]
    return {"oof_auc": float(roc_auc_score(y, oof)),
            "fold_auc_mean": float(np.mean(fold_aucs)), "fold_auc_sd": float(np.std(fold_aucs, ddof=1)),
            "fold_aucs": fold_aucs,
            "balanced_accuracy": float(balanced_accuracy_score(y, (oof >= 0.5).astype(int))),
            "average_precision": float(average_precision_score(y, oof)), "chosen": chosen}, oof

def main():
    meta = load_metadata()
    read_counts = load_read_counts(meta)
    m = meta[meta.hardy >= 1].copy()
    y = (m.hardy >= 3).astype(int).values
    rc = read_counts[m.external_id]
    rc = rc[(rc >= 10).sum(axis=1) >= int(0.5 * rc.shape[1])]
    logrc = np.log(rc.replace(0, np.nan))
    size_factors = np.exp(logrc.sub(logrc.mean(axis=1), axis=0).median(axis=0))
    X = np.log2(rc.div(size_factors, axis=1) + 1).T.values.astype(np.float32)
    cov = np.column_stack([m.ischemic.values, m.age.values,
                           (m.sex == "female").astype(float),
                           (m.tissue == "AtrialAppendage").astype(float)])
    print(f"Feature matrix {X.shape}, prevalence {y.mean():.3f}")
    results = {}
    for name, use_cov in [("genes_only", False), ("genes_plus_covariates", True)]:
        results[name], oof = nested(X, y, cov if use_cov else None)
        np.save(os.path.join(RESULTS, f"oof_{name}.npy"), oof)
        print(name, results[name]["oof_auc"])
    outer = StratifiedKFold(5, shuffle=True, random_state=42)
    oof = np.zeros(len(y))
    for tr, te in outer.split(cov, y):
        sc = StandardScaler().fit(cov[tr])
        clf = LogisticRegression(C=1.0, max_iter=1000, class_weight="balanced").fit(sc.transform(cov[tr]), y[tr])
        oof[te] = clf.predict_proba(sc.transform(cov[te]))[:, 1]
    results["covariates_only"] = {"oof_auc": float(roc_auc_score(y, oof)),
                                  "balanced_accuracy": float(balanced_accuracy_score(y, (oof >= 0.5).astype(int)))}
    with open(os.path.join(RESULTS, "ml_metrics.json"), "w") as fh:
        json.dump(results, fh, indent=2)
    print(json.dumps(results, indent=2))

if __name__ == "__main__":
    main()
