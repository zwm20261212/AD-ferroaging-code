# -*- coding: utf-8 -*-
import sys, os, json
sys.path.insert(0, r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\pylibs")
import numpy as np, pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import roc_auc_score
import statsmodels.api as sm

BASE = r"C:\Users\Serendipity\Desktop\BMC Neurology\AD.FerroAging"
OUT = r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\reanalysis"
META = json.load(open(r"C:\Users\Serendipity\Desktop\BMC Neurology\_work\geo_series_matrix_meta.json", encoding="utf-8"))
G5 = ["YAP1", "BCL6", "EMP1", "ICA1", "E2F3"]

def load(p):
    df = pd.read_csv(p, sep="\t", index_col=0); df.index = df.index.astype(str); return df

res = {}

# ---------- 1. Table 2 dataset characteristics ----------
def num(x):
    try:
        return float(str(x).replace(">", "").strip())
    except Exception:
        return np.nan

def summarize(acc, label, diag_field_candidates, age_candidates, sex_candidates, pmi_candidates=None, region_field=None):
    ss = META[acc]
    ages, sexes, pmis, dx, regions = [], [], [], [], []
    def first(d, keys):
        for k in keys:
            for key in d:
                if key.lower() == k.lower():
                    return d[key]
        return None
    for s in ss:
        c = s.get("chars", {})
        a = first(c, age_candidates)
        if a is not None: ages.append(num(a))
        sx = first(c, sex_candidates)
        if sx: sexes.append(str(sx).strip().lower()[0])
        if pmi_candidates:
            pm = first(c, pmi_candidates)
            if pm is not None: pmis.append(num(pm))
        if region_field:
            rg = first(c, region_field)
            if rg: regions.append(rg)
        t = s.get("title", "").lower()
        if "alzheimer" in t or t.startswith("ad") or "_ad" in t or "affected" in t: dx.append("AD")
        elif "control" in t or "cnt" in t or "non-ad" in t or "normal" in t: dx.append("control")
        elif "parkinson" in t or "_pd" in t: dx.append("PD")
        else: dx.append("?")
    out = dict(label=label, n=len(ss), AD=int(dx.count("AD")), control=int(dx.count("control")),
               other=int(len(dx) - dx.count("AD") - dx.count("control")),
               age_mean=round(float(np.nanmean(ages)), 1) if ages else None,
               age_sd=round(float(np.nanstd(ages, ddof=1)), 1) if len(ages) > 1 else None,
               female_pct=round(100 * sexes.count("f") / len(sexes), 1) if sexes else None,
               pmi_mean=round(float(np.nanmean(pmis)), 1) if pmis else None,
               pmi_sd=round(float(np.nanstd(pmis, ddof=1)), 1) if len(pmis) > 1 else None,
               regions=dict(pd.Series(regions).value_counts()) if regions else None,
               platform=ss[0].get("platform", ""))
    return out

res["table2"] = [
    summarize("GSE29378", "Training", ["diagnosis"], ["age(years)", "age"], ["gender", "sex"], ["postmorteminterval(hours)"], "regioninhippocampus"),
    summarize("GSE36980", "Training", ["diagnosis"], ["age"], ["sex"], None, "tissue"),
    summarize("GSE5281", "Training", ["disease state"], ["age"], ["sex"], None, "organ region"),
    summarize("GSE132903", "Validation", ["diagnosis"], ["expired_age (years)"], ["sex"], None, "tissue"),
    summarize("GSE37263", "Validation", ["disease status"], ["age"], ["sex"], ["pmi"], "tissue"),
    summarize("GSE161045", "Single-cell", ["diagnosis"], ["age"], ["sex"], None, "tissue"),
]
for t in res["table2"]: print(t)

# ---------- 2. DeLong / bootstrap comparison published vs leak-free ----------
def auc(y, p): return roc_auc_score(y, p)
dt = load(os.path.join(BASE, r"19.ML\data.train.txt")); dte = load(os.path.join(BASE, r"19.ML\data.test.txt"))
yp_te = dte["Type"].astype(int).values
pub = np.load(os.path.join(OUT, "pred_pub.npy")) if os.path.exists(os.path.join(OUT, "pred_pub.npy")) else None
# recompute published preds
GENES = [g for g in pd.read_csv(os.path.join(BASE, r"18.MLdata\diffGene.txt"), sep="\t", header=None)[0].astype(str) if g != "BRD7"]
Xp_tr = dt.loc[:, GENES].values.astype(float); yp_tr = dt["Type"].astype(int).values
m = RandomForestClassifier(n_estimators=500, max_features="sqrt", random_state=2024, n_jobs=1).fit(Xp_tr, yp_tr)
pub = m.predict_proba(dte.loc[:, GENES].values.astype(float))[:, 1]
rng = np.random.default_rng(2024)
boot = []
for i in ["GSE132903", "GSE37263"]:
    y = yp_te[:195] if i == "GSE132903" else yp_te[195:]
    p1 = np.load(os.path.join(OUT, f"pred_leakfree_{i}.npy")); p0 = pub[:195] if i == "GSE132903" else pub[195:]
    d = []
    for b in range(2000):
        idx = rng.integers(0, len(y), len(y))
        if len(np.unique(y[idx])) < 2: continue
        d.append(auc(y[idx], p1[idx]) - auc(y[idx], p0[idx]))
    res[f"delta_{i}"] = {"auc_published": round(auc(y, p0), 4), "auc_leakfree": round(auc(y, p1), 4),
                          "delta": round(auc(y, p1) - auc(y, p0), 4),
                          "ci_lo": round(float(np.percentile(d, 2.5)), 4), "ci_hi": round(float(np.percentile(d, 97.5)), 4)}
print(res.get("delta_GSE132903"), res.get("delta_GSE37263"))

# ---------- 3. VIF for the five genes ----------
X5 = dt.loc[:, G5].values.astype(float)
vif = {}
for j, g in enumerate(G5):
    yj = X5[:, j]; Xo = np.delete(X5, j, axis=1)
    Xc = sm.add_constant(Xo)
    r2 = sm.OLS(yj, Xc).fit().rsquared
    vif[g] = round(float(1 / max(1 - r2, 1e-9)), 2)
res["vif_5genes"] = vif
print("VIF", vif)

# ---------- 4. Five-gene RF CV AUC ----------
skf = StratifiedKFold(5, shuffle=True, random_state=7)
aucs = []
for rep in range(10):
    skf = StratifiedKFold(5, shuffle=True, random_state=100 + rep)
    for tr, te in skf.split(X5, yp_tr):
        mm = RandomForestClassifier(n_estimators=500, max_features="sqrt", random_state=2024, n_jobs=1).fit(X5[tr], yp_tr[tr])
        aucs.append(roc_auc_score(yp_tr[te], mm.predict_proba(X5[te])[:, 1]))
res["rf5_cv"] = {"mean": round(float(np.mean(aucs)), 4), "sd": round(float(np.std(aucs, ddof=1)), 4)}
print("RF5 CV", res["rf5_cv"])

# ---------- 5. CIBERSORT summary ----------
cib = pd.read_csv(os.path.join(BASE, r"25.CIBERSORT\CIBERSORT.txt"), sep="\t")
last_cols = cib.columns[-2:].tolist()
res["cibersort"] = {"n": int(len(cib)), "last_cols": last_cols,
                    "p_lt_005": int((pd.to_numeric(cib[last_cols[0]], errors="coerce") < 0.05).sum())}
print("CIBERSORT", res["cibersort"])

# ---------- 6. Top enrichment terms ----------
go = pd.read_csv(os.path.join(BASE, r"14.GO\GO.txt"), sep="\t")
kegg = pd.read_csv(os.path.join(BASE, r"15.KEGG\KEGG.txt"), sep="\t")
res["go_top"] = go.sort_values("p.adjust").head(6)[["ONTOLOGY", "Description", "Count", "pvalue", "p.adjust"]].to_dict("records")
res["kegg_top"] = kegg.sort_values("p.adjust").head(6)[["Description", "Count", "pvalue", "p.adjust"]].to_dict("records")
print(pd.DataFrame(res["go_top"]))
print(pd.DataFrame(res["kegg_top"]))

# ---------- 7. AUCmatrix: rank by training AUC ----------
au = pd.read_csv(os.path.join(BASE, r"19.ML\model.AUCmatrix.txt"), sep="\t")
au["mean3"] = au[["Train", "GSE132903", "GSE37263"]].mean(axis=1)
res["aucmatrix"] = {"n": int(len(au)),
                    "top_mean": au.sort_values("mean3", ascending=False).head(5)[["Method", "Train", "GSE132903", "GSE37263", "mean3"]].round(4).to_dict("records"),
                    "top_train": au.sort_values("Train", ascending=False).head(3)[["Method", "Train"]].round(4).to_dict("records")}
print(res["aucmatrix"])

json.dump(res, open(os.path.join(OUT, "extra_stats.json"), "w"), indent=1, ensure_ascii=False, default=str)
print("saved")
