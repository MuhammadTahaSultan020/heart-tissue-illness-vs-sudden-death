"""
Step 3: Build feature matrix from significant genes and train classifiers.
Reports three models honestly, including a real performance/interpretability trade-off
discovered during this project (see README).
Requires the 'cardio-ml' conda environment.
"""
import pandas as pd
import numpy as np
from sklearn.model_selection import train_test_split
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import classification_report, roc_auc_score

print("Loading significant genes and building normalized feature matrix...")
sig = pd.read_csv("results/significant_genes_FINAL_v2.csv", index_col=0)
counts = pd.read_csv("data/heart_counts.csv", index_col=0).T
meta = pd.read_csv("data/heart_metadata.csv")
meta = meta.dropna(subset=["gtex.dthhrdy"])
meta["group"] = meta["gtex.dthhrdy"].apply(lambda x: "sudden_healthy" if x in [0, 1, 2] else "post_illness")
meta = meta.set_index("external_id")

sig_genes = [g for g in sig.index if g in counts.columns]
counts_sig = counts.loc[meta.index, sig_genes]

# Median-of-ratios normalization + log2 transform
log_counts = np.log(counts_sig.replace(0, np.nan))
size_factors = np.exp(log_counts.sub(log_counts.mean(axis=0), axis=1).median(axis=1))
X = np.log2(counts_sig.div(size_factors, axis=0) + 1)
y = meta.loc[X.index, "group"].map({"post_illness": 1, "sudden_healthy": 0})

print(f"Feature matrix: {X.shape}, class balance: {y.value_counts(normalize=True).to_dict()}")

X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, stratify=y, random_state=42)
scaler = StandardScaler()
X_train_s = scaler.fit_transform(X_train)
X_test_s = scaler.transform(X_test)

print("\n=== Model 1: Standard logistic regression, all genes ===")
m1 = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)
m1.fit(X_train_s, y_train)
print(classification_report(y_test, m1.predict(X_test_s), target_names=["sudden_healthy", "post_illness"]))
print("ROC-AUC:", roc_auc_score(y_test, m1.predict_proba(X_test_s)[:, 1]))

print("\n=== Model 2: L1-regularized logistic regression (primary model) ===")
m2 = LogisticRegression(max_iter=2000, class_weight="balanced", penalty="l1", solver="liblinear", C=0.1, random_state=42)
m2.fit(X_train_s, y_train)
print(classification_report(y_test, m2.predict(X_test_s), target_names=["sudden_healthy", "post_illness"]))
print("ROC-AUC:", roc_auc_score(y_test, m2.predict_proba(X_test_s)[:, 1]))

print("\n=== Model 3: Top-50 DE genes only (interpretability-focused) ===")
top50 = sig.sort_values("padj").head(50).index.tolist()
top50 = [g for g in top50 if g in X_train.columns]
scaler3 = StandardScaler()
X_train3 = scaler3.fit_transform(X_train[top50])
X_test3 = scaler3.transform(X_test[top50])
m3 = LogisticRegression(max_iter=1000, class_weight="balanced", random_state=42)
m3.fit(X_train3, y_train)
print(classification_report(y_test, m3.predict(X_test3), target_names=["sudden_healthy", "post_illness"]))
print("ROC-AUC:", roc_auc_score(y_test, m3.predict_proba(X_test3)[:, 1]))
