# -*- coding: utf-8 -*-
"""Sensitivity analyses for ComBat:
(a) batch only (joint ComBat, no biological covariate)
(b) batch + diagnosis as a preserved biological covariate
"""
import sys, os, json
sys.path.insert(0, r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\pylibs")
sys.path.insert(0, r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\nc\neuroCombat-0.2.12")
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from neuroCombat import neuroCombat

BASE = r"C:\Users\Serendipity\Desktop\BMC Neurology\AD.FerroAging"
OUT = r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\reanalysis"

diff = pd.read_csv(os.path.join(BASE, r"18.MLdata\diffGene.txt"), sep="\t", header=None)[0].astype(str).tolist()
GENES = [g for g in diff if g != "BRD7"]

def load(p):
    df = pd.read_csv(p, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df

train = load(os.path.join(BASE, r"4.sva\merge.preNorm.txt"))
t132 = load(os.path.join(BASE, r"18.MLdata\GSE132903.normalize.txt"))
t372 = load(os.path.join(BASE, r"18.MLdata\GSE37263.normalize.txt"))
parts = []
for df, name in [(train, None), (t132, "GSE132903"), (t372, "GSE37263")]:
    d = df.loc[GENES].copy()
    if name is not None:
        d.columns = [f"{name}__{c}" for c in d.columns]
    parts.append(d)
df = pd.concat(parts, axis=1)
cols = df.columns.tolist()

def batch_of(c):
    for g in ["GSE29378", "GSE36980", "GSE5281"]:
        if c.startswith(g + "_"): return g
    if c.startswith("GSE132903__"): return "GSE132903"
    if c.startswith("GSE37263__"): return "GSE37263"
    raise ValueError(c)

batch = np.array([batch_of(c) for c in cols])
y = np.array([1 if (c.lower().endswith("treat") or c.lower().endswith("_ad")) else 0 for c in cols])
base_cov = pd.DataFrame({"batch": batch, "diagnosis": y}, index=cols)
train_cols = [c for c in cols if batch_of(c) in ("GSE29378", "GSE36980", "GSE5281")]
ytr = np.array([1 if (c.lower().endswith("treat") or c.lower().endswith("_ad")) else 0 for c in train_cols])

def boot_ci(y_true, p, n=2000, seed=2024):
    rng = np.random.default_rng(seed)
    aucs = []
    for _ in range(n):
        idx = rng.integers(0, len(y_true), len(y_true))
        if len(np.unique(y_true[idx])) < 2:
            continue
        aucs.append(roc_auc_score(y_true[idx], p[idx]))
    return float(np.percentile(aucs, 2.5)), float(np.percentile(aucs, 97.5))

var = {
    "batch_only": dict(covars=base_cov, categorical_cols=None),
    "batch_plus_diagnosis": dict(covars=base_cov, categorical_cols=["diagnosis"]),
}
out = {}
for name, kw in var.items():
    res = neuroCombat(dat=df, covars=base_cov, batch_col="batch", categorical_cols=kw.get("categorical_cols"))
    corr = pd.DataFrame(res["data"], index=df.index, columns=cols)
    print(name, "nan", int(corr.isna().sum().sum()))
    rf = RandomForestClassifier(n_estimators=500, max_features="sqrt", random_state=2024, n_jobs=1)
    Xtr = corr[train_cols].T.values.astype(float)
    rf.fit(Xtr, ytr)
    tr_auc = roc_auc_score(ytr, rf.predict_proba(Xtr)[:, 1])
    out[name] = {"train_auc": round(float(tr_auc), 4), "cohorts": {}}
    for nm in ["GSE132903", "GSE37263"]:
        test_cols = [c for c in cols if batch_of(c) == nm]
        Xte = corr[test_cols].T.values.astype(float)
        yte = np.array([1 if (c.lower().endswith("treat") or c.lower().endswith("_ad")) else 0 for c in test_cols])
        p = rf.predict_proba(Xte)[:, 1]
        auc = roc_auc_score(yte, p); lo, hi = boot_ci(yte, p)
        out[name]["cohorts"][nm] = {"n": int(len(yte)), "auc": round(float(auc), 4), "ci": [round(lo, 4), round(hi, 4)]}
        print(" ", nm, out[name]["cohorts"][nm])
    print(" train AUC", out[name]["train_auc"])

json.dump(out, open(os.path.join(OUT, "covcombat_results.json"), "w"), indent=1)
print("DONE")
