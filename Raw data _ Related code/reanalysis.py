# -*- coding: utf-8 -*-
"""Leak-free re-analysis for the revised manuscript (BMC Neurology).
Compares the published pipeline (joint ComBat across training+validation cohorts)
with re-analyses in which validation cohorts play no role in batch correction,
model training, or model selection.
"""
import sys, os, json
sys.path.insert(0, r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\pylibs")
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold, StratifiedGroupKFold
from sklearn.metrics import roc_auc_score, brier_score_loss, accuracy_score
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = r"C:\Users\Serendipity\Desktop\BMC Neurology\AD.FerroAging"
OUT = r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\reanalysis"
os.makedirs(OUT, exist_ok=True)
META = json.load(open(r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\geo_series_matrix_meta.json", encoding="utf-8"))

def load(p):
    df = pd.read_csv(p, sep="\t", index_col=0)
    df.index = df.index.astype(str)
    return df

def labels_from_cols(cols):
    return np.array([1 if c.lower().endswith("treat") or c.lower().endswith("_ad") else 0 for c in cols])

def to_xy(df):
    y = labels_from_cols(df.columns.tolist())
    # expression matrix is genes x samples; transpose
    X = df.T.values.astype(float)
    return X, y

def zscore_ds(X):
    mu = X.mean(0, keepdims=True); sd = X.std(0, ddof=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (X - mu) / sd

def rf():
    return RandomForestClassifier(n_estimators=500, max_features="sqrt", random_state=2024, n_jobs=1)

# ---------- DeLong ----------
def _compute_midrank(x):
    J = np.argsort(x); Z = x[J]; N = len(x)
    T = np.zeros(N, dtype=float); i = 0
    while i < N:
        j = i
        while j < N and Z[j] == Z[i]:
            j += 1
        T[i:j] = 0.5 * (i + j - 1) + 1
        i = j
    T2 = np.empty(N, dtype=float); T2[J] = T
    return T2

def _fastDeLong(predictions_sorted_transposed, label_1_count):
    m = label_1_count; n = predictions_sorted_transposed.shape[1] - m
    positive = predictions_sorted_transposed[:, :m]; negative = predictions_sorted_transposed[:, m:]
    k = predictions_sorted_transposed.shape[0]
    tx = np.empty([k, m]); ty = np.empty([k, n]); tz = np.empty([k, m + n])
    for r in range(k):
        tx[r, :] = _compute_midrank(positive[r, :])
        ty[r, :] = _compute_midrank(negative[r, :])
        tz[r, :] = _compute_midrank(predictions_sorted_transposed[r, :])
    aucs = tz[:, :m].sum(axis=1) / m / n - float(m + 1.0) / 2.0 / n
    v01 = (tz[:, :m] - tx[:, :]) / n
    v10 = 1.0 - (tz[:, m:] - ty[:, :]) / m
    sx = np.cov(v01); sy = np.cov(v10)
    delongcov = sx / m + sy / n
    return aucs, delongcov

def delong_ci(y, p, alpha=0.05):
    y = np.asarray(y).astype(int); p = np.asarray(p, dtype=float)
    m = int(y.sum()); n = len(y) - m
    pos = p[y == 1]; neg = p[y == 0]
    tz = _compute_midrank(p)
    tx = _compute_midrank(pos); ty = _compute_midrank(neg)
    tz_pos = tz[y == 1]; tz_neg = tz[y == 0]
    auc = (tz_pos.sum() - m * (m + 1) / 2.0) / (m * n)
    v01 = (tz_pos - tx) / n
    v10 = 1.0 - (tz_neg - ty) / m
    var = np.var(v01, ddof=1) / m + np.var(v10, ddof=1) / n
    se = float(np.sqrt(max(var, 1e-12)))
    z = 1.959963984540054
    return float(auc), float(max(0.0, auc - z * se)), float(min(1.0, auc + z * se)), se

def metrics(y, p):
    auc, lo, hi, se = delong_ci(y, p)
    pred = (p >= 0.5).astype(int)
    tp = int(((pred == 1) & (y == 1)).sum()); tn = int(((pred == 0) & (y == 0)).sum())
    fp = int(((pred == 1) & (y == 0)).sum()); fn = int(((pred == 0) & (y == 1)).sum())
    sens = tp / (tp + fn) if tp + fn else float("nan")
    spec = tn / (tn + fp) if tn + fp else float("nan")
    ppv = tp / (tp + fp) if tp + fp else float("nan")
    npv = tn / (tn + fn) if tn + fn else float("nan")
    brier = brier_score_loss(y, p)
    # calibration: logistic regression y ~ logit(p)
    eps = 1e-6
    lp = np.log(np.clip(p, eps, 1 - eps) / (1 - np.clip(p, eps, 1 - eps)))
    A = np.vstack([np.ones_like(lp), lp]).T
    try:
        beta = np.linalg.lstsq(A, y.astype(float), rcond=None)[0] if False else None
        # proper logistic fit via IRLS
        b = np.zeros(2)
        for _ in range(50):
            eta = A @ b; mu = 1 / (1 + np.exp(-eta)); W = mu * (1 - mu) + 1e-9
            z = eta + (y - mu) / W
            b = np.linalg.solve(A.T @ (W[:, None] * A), A.T @ (W * z))
        cal_int, cal_slope = float(b[0]), float(b[1])
    except Exception:
        cal_int, cal_slope = float("nan"), float("nan")
    return dict(n=int(len(y)), auc=round(auc, 4), auc_lo=round(lo, 4), auc_hi=round(hi, 4),
                auc_se=round(se, 4), acc=round(accuracy_score(y, pred), 4),
                sens=round(float(sens), 4), spec=round(float(spec), 4),
                ppv=round(float(ppv), 4), npv=round(float(npv), 4),
                brier=round(float(brier), 4), cal_int=round(cal_int, 3), cal_slope=round(cal_slope, 3))

# ---------- data ----------
diff = pd.read_csv(os.path.join(BASE, r"18.MLdata\diffGene.txt"), sep="\t", header=None)[0].astype(str).tolist()
GENES = [g for g in diff if g != "BRD7"]
print("genes used:", len(GENES))

train_pre = load(os.path.join(BASE, r"4.sva\merge.preNorm.txt"))
t132 = load(os.path.join(BASE, r"18.MLdata\GSE132903.normalize.txt"))
t372 = load(os.path.join(BASE, r"18.MLdata\GSE37263.normalize.txt"))

# sanity: BRD7 absent where?
for nm, df in [("train_pre", train_pre), ("GSE132903", t132), ("GSE37263", t372), ("GSE5281", load(os.path.join(BASE, r"4.sva\GSE5281.normalize.txt"))), ("GSE36980", load(os.path.join(BASE, r"4.sva\GSE36980.normalize.txt"))), ("GSE29378", load(os.path.join(BASE, r"4.sva\GSE29378.normalize.txt")))]:
    print(nm, "BRD7 present:", "BRD7" in df.index, "| 37 present:", sum(g in df.index for g in GENES))

# build dataset frames: genes x samples -> samples x genes (37)
def subset(df):
    missing = [g for g in GENES if g not in df.index]
    assert not missing, missing
    return df.loc[GENES, :]

ds = {}
# split training by dataset prefix
cols = train_pre.columns.tolist()
for gse in ["GSE29378", "GSE36980", "GSE5281"]:
    sub = [c for c in cols if c.startswith(gse + "_")]
    d = subset(train_pre[sub])
    X, y = to_xy(d)
    ds[gse] = (X, y, sub)
    print(gse, X.shape, "y:", int(y.sum()), "/", len(y))
for nm, df in [("GSE132903", t132), ("GSE37263", t372)]:
    d = subset(df)
    X, y = to_xy(d)
    ds[nm] = (X, y, df.columns.tolist())
    print(nm, X.shape, "y:", int(y.sum()), "/", len(y))

# published path (joint ComBat outputs); these files are samples x genes
dt = load(os.path.join(BASE, r"19.ML\data.train.txt"))
dte = load(os.path.join(BASE, r"19.ML\data.test.txt"))
Xp_tr = dt.loc[:, GENES].values.astype(float)
yp_tr = dt["Type"].astype(int).values
Xp_te = dte.loc[:, GENES].values.astype(float)
yp_te = dte["Type"].astype(int).values
pub_model = rf().fit(Xp_tr, yp_tr)
pub_p = pub_model.predict_proba(Xp_te)[:, 1]
# cohort split by row order: first 195 GSE132903, last 16 GSE37263 (verify with GSM ranges)
print("test idx head", dte.index[:3].tolist(), "tail", dte.index[-3:].tolist())
res = {"published": {}, "leakfree": {}, "lodo": {}, "no_lcm": {}, "nested_cv": {}, "nested_cv_grouped": {}, "raw": {}}
res["published"]["GSE132903"] = metrics(yp_te[:195], pub_p[:195])
res["published"]["GSE37263"] = metrics(yp_te[195:], pub_p[195:])

# ---------- leak-free: per-dataset z-score, train on all three ----------
Ztr = {k: zscore_ds(ds[k][0]) for k in ["GSE29378", "GSE36980", "GSE5281"]}
Xz = np.vstack([Ztr["GSE29378"], Ztr["GSE36980"], Ztr["GSE5281"]])
yz = np.concatenate([ds[k][1] for k in ["GSE29378", "GSE36980", "GSE5281"]])
model_lf = rf().fit(Xz, yz)
for nm in ["GSE132903", "GSE37263"]:
    Xte = zscore_ds(ds[nm][0])
    p = model_lf.predict_proba(Xte)[:, 1]
    res["leakfree"][nm] = metrics(ds[nm][1], p)
    np.save(os.path.join(OUT, f"pred_leakfree_{nm}.npy"), p)

# ---------- leave-one-dataset-out within training ----------
for held in ["GSE29378", "GSE36980", "GSE5281"]:
    others = [k for k in ["GSE29378", "GSE36980", "GSE5281"] if k != held]
    Xo = np.vstack([zscore_ds(ds[k][0]) for k in others]); yo = np.concatenate([ds[k][1] for k in others])
    m = rf().fit(Xo, yo)
    Xh = zscore_ds(ds[held][0])
    p = m.predict_proba(Xh)[:, 1]
    res["lodo"][held] = metrics(ds[held][1], p)

# ---------- excluding LCM dataset GSE5281 ----------
Xo = np.vstack([Ztr["GSE29378"], Ztr["GSE36980"]]); yo = np.concatenate([ds["GSE29378"][1], ds["GSE36980"][1]])
m = rf().fit(Xo, yo)
for nm in ["GSE5281", "GSE132903", "GSE37263"]:
    Xte = zscore_ds(ds[nm][0])
    p = m.predict_proba(Xte)[:, 1]
    res["no_lcm"][nm] = metrics(ds[nm][1], p)

# ---------- nested CV within training (stratified) ----------
skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=2024)
aucs = []
for rep in range(10):
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=100 + rep)
    for tr, te in skf.split(Xz, yz):
        m = rf().fit(Xz[tr], yz[tr])
        aucs.append(roc_auc_score(yz[te], m.predict_proba(Xz[te])[:, 1]))
res["nested_cv"] = {"repeats": 10, "folds": 5, "auc_mean": round(float(np.mean(aucs)), 4), "auc_sd": round(float(np.std(aucs, ddof=1)), 4), "auc_min": round(float(np.min(aucs)), 4), "auc_max": round(float(np.max(aucs)), 4)}

# ---------- grouped CV (donor groups for GSE29378) ----------
donor = {}
for s in META["GSE29378"]:
    donor[s["gsm"]] = "D" + str(s["chars"].get("subjectnumber", s["gsm"]))
groups = []
for k in ["GSE29378", "GSE36980", "GSE5281"]:
    for c in ds[k][2]:
        gsm = c.split("_")[1]
        groups.append(donor.get(gsm, "solo_" + gsm))
groups = np.array(groups)
print("groups unique:", len(set(groups)), "of", len(groups))
sgkf = StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=2024)
gaucs = []
for tr, te in sgkf.split(Xz, yz, groups):
    m = rf().fit(Xz[tr], yz[tr])
    gaucs.append(roc_auc_score(yz[te], m.predict_proba(Xz[te])[:, 1]))
res["nested_cv_grouped"] = {"folds": 5, "auc_mean": round(float(np.mean(gaucs)), 4), "auc_sd": round(float(np.std(gaucs, ddof=1)), 4), "aucs": [round(float(a), 4) for a in gaucs]}

# ---------- raw (no standardization) ----------
Xr = np.vstack([ds[k][0] for k in ["GSE29378", "GSE36980", "GSE5281"]])
m = rf().fit(Xr, yz)
for nm in ["GSE132903", "GSE37263"]:
    res["raw"][nm] = metrics(ds[nm][1], m.predict_proba(ds[nm][0])[:, 1])

json.dump(res, open(os.path.join(OUT, "results.json"), "w"), indent=1, ensure_ascii=False)
print(json.dumps(res, indent=1, ensure_ascii=False))

# ---------- figures ----------
from sklearn.metrics import roc_curve
fig, axes = plt.subplots(1, 2, figsize=(11, 4.6))
for ax, nm in zip(axes, ["GSE132903", "GSE37263"]):
    ax.plot([0, 1], [0, 1], "--", color="grey", lw=1)
    y = ds[nm][1]
    # published
    p_pub = pub_p[:195] if nm == "GSE132903" else pub_p[195:]
    fpr, tpr, _ = roc_curve(y, p_pub); ax.plot(fpr, tpr, color="#1f77b4", lw=1.6, label=f"Published (joint ComBat): AUC {roc_auc_score(y, p_pub):.3f}")
    p_lf = np.load(os.path.join(OUT, f"pred_leakfree_{nm}.npy"))
    fpr, tpr, _ = roc_curve(y, p_lf); ax.plot(fpr, tpr, color="#d62728", lw=1.6, label=f"Leak-free: AUC {roc_auc_score(y, p_lf):.3f}")
    ax.set_xlabel("1 - Specificity"); ax.set_ylabel("Sensitivity"); ax.set_title(nm); ax.legend(loc="lower right", fontsize=8)
    ax.set_xlim(0, 1); ax.set_ylim(0, 1.02)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "fig_roc_leakfree.png"), dpi=300); plt.close()

print("DONE", OUT)
