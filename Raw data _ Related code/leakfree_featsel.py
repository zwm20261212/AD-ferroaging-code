import os, json
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, false_discovery_control
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score, accuracy_score, brier_score_loss

BASE = r"C:\Users\Serendipity\Desktop\BMC Neurology\AD.FerroAging"
OUT = r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\reanalysis"
os.makedirs(OUT, exist_ok=True)

inter = [l.strip() for l in open(os.path.join(BASE, r"13.venn\interGenes.txt"), encoding="utf-8") if l.strip()]
print("candidate genes:", len(inter))

tr = pd.read_csv(os.path.join(BASE, r"4.sva\merge.normalize.txt"), sep="\t", index_col=0)
tr.index = tr.index.astype(str)
print("training matrix:", tr.shape)
genes = [g for g in inter if g in tr.index]
print("present in training:", len(genes))

X = tr.loc[genes]
y = np.array([1 if s.endswith("_Treat") else 0 for s in X.columns])
print("training labels:", int(y.sum()), "AD /", int((1 - y).sum()), "control")

pvals = {}
for g in genes:
    a = X.loc[g].values.astype(float)[y == 1]
    b = X.loc[g].values.astype(float)[y == 0]
    try:
        pvals[g] = float(mannwhitneyu(a, b, alternative="two-sided").pvalue)
    except ValueError:
        pvals[g] = 1.0

order = sorted(pvals, key=lambda g: pvals[g])
sel = [g for g in order if pvals[g] < 0.05]
padj = false_discovery_control([pvals[g] for g in order])
bh = [g for g, q in zip(order, padj) if q < 0.05]
print("selected unadjusted:", len(sel), sel)
print("BH-significant:", len(bh))

def load_eval(name):
    df = pd.read_csv(os.path.join(BASE, "18.MLdata", name + ".normalize.txt"), sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df

def zscore_rows(df, cols):
    sub = df.loc[cols]
    mu = sub.mean(axis=1)
    sd = sub.std(axis=1).replace(0, np.nan)
    return ((sub.sub(mu, axis=0)).div(sd, axis=0)).T

def labels_for(index):
    return np.array([1 if s.endswith("_Treat") else 0 for s in index])

def evaluate(features, tag):
    Ztr = zscore_rows(tr, features)
    rf = RandomForestClassifier(n_estimators=500, max_features="sqrt", random_state=2024, n_jobs=1)
    rf.fit(Ztr.values, y)
    out = {"n_features": len(features)}
    for name in ["GSE132903", "GSE37263"]:
        df = load_eval(name)
        avail = [g for g in features if g in df.index]
        if len(avail) != len(features):
            raise ValueError(f"{name}: missing {sorted(set(features) - set(avail))}")
        Z = zscore_rows(df, avail)
        yy = labels_for(Z.index)
        p = rf.predict_proba(Z.values)[:, 1]
        out[name] = {
            "auc": float(roc_auc_score(yy, p)),
            "brier": float(brier_score_loss(yy, p)),
            "accuracy": float(accuracy_score(yy, (p >= 0.5).astype(int))),
            "n_available": len(avail),
        }
    print(tag, json.dumps(out, indent=1))
    return out

sel_eval = [g for g in sel if g != "BRD7"]  # BRD7 absent from the GSE37263 platform
_903 = load_eval("GSE132903")
_372 = load_eval("GSE37263")
common = [g for g in genes if g in _903.index and g in _372.index]
print("candidates common to both evaluation platforms:", len(common))
del _903, _372
res = {
    "selected_unadjusted": sel,
    "selected_bh": bh,
    "selected_evaluated": sel_eval,
    "training_only": evaluate(sel_eval, "training-only selection"),
    "all_candidates": evaluate(common, "all candidates common to both evaluation cohorts"),
}
json.dump(res, open(os.path.join(OUT, "leakfree_featsel.json"), "w"), indent=1)
print("saved")
