"""
Which associations survive scrutiny?

03_targeted_models.py found ABCB1 alone reaching CV R2 = 0.170 - the largest
effect in the project. This script subjects each candidate gene to the same
battery: rank-based correlation, leave-one-out influence, outlier exclusion,
rank-transformed cross-validation, and CV-seed stability.

The result reverses the ranking. ABCB1, the biggest effect, fails every check.
SLFN11, a much smaller effect, passes all of them.

Why ABCB1 fails: its expression is strongly right-skewed (skew 2.76) and the
single most influential line is NCI/ADR-RES - an adriamycin-resistant line
derived from OVCAR-8, included in the NCI-60 *because* it overexpresses
MDR1/P-glycoprotein, and an ICLAC-registered misidentified line long labelled
MCF-7/ADR.
  Liscovitch & Ravid (2007) Cancer Lett 245:350-2  PMID 16504380
  https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm
  Cellosaurus CVCL_1452
Using a line that was selected for ABCB1-mediated doxorubicin resistance to
test whether ABCB1 predicts doxorubicin resistance is circular.

Usage: python src/05_robustness.py
"""

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, rankdata
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score

GENES = ["ABCB1", "TOP2A", "SLFN11"]
FLAGGED = "OV:NCI/ADR-RES"
HIGH = 1.0
SEEDS = 20
N_PERM = 500

expr = pd.read_csv("data/expression_nci60.csv", index_col=0)
act = pd.read_csv("data/activity_doxorubicin.csv", index_col=0)
ann = pd.read_csv("data/cellline_annot.csv", index_col=0)
X = expr.T
y = act.iloc[:, 0]
X.index, y.index = X.index.astype(str), y.index.astype(str)
c = X.index.intersection(y.index)
X, y = X.loc[c], y.loc[c]
X, y = X.loc[y.notna()], y.loc[y.notna()]
X = X.loc[:, X.notna().all()]
yv, names = y.values, np.array(X.index)
tissue = ann.loc[X.index, "tissues"] if "tissues" in ann.columns else None

def cv_r2(a, yy, seed=0):
    return r2_score(yy, cross_val_predict(
        LinearRegression(), np.asarray(a).reshape(-1, 1), yy,
        cv=KFold(5, shuffle=True, random_state=seed)))

def perm_p(a, yy, obs, n=N_PERM):
    rng = np.random.default_rng(0)
    hits = sum(cv_r2(a, rng.permutation(yy)) >= obs for _ in range(n))
    return (hits + 1) / (n + 1)

# ---- who are the high-ABCB1 lines? ----
hi = X["ABCB1"].values > HIGH
print(f"=== the {hi.sum()} cell lines with ABCB1 > {HIGH} ===")
for n_, v_ in sorted(zip(names[hi], X['ABCB1'].values[hi]), key=lambda z: -z[1]):
    t_ = f"  [{tissue[n_]}]" if tissue is not None else ""
    flag = "   <- engineered MDR model" if n_ == FLAGGED else ""
    print(f"  {n_:<18} ABCB1 = {v_:+.2f}{t_}{flag}")
if tissue is not None:
    print("\nOnly one of these is an engineered line. Renal carcinoma lines")
    print("constitutively express high MDR1/P-gp, and renal is over-represented:")
    comp = pd.DataFrame({"panel": tissue.value_counts(),
                         "high_ABCB1": tissue[hi].value_counts()}).fillna(0).astype(int)
    print(comp.to_string())

# ---- the battery ----
keep = names != FLAGGED
m = ~hi
print(f"\n=== robustness battery ===")
hdr = (f"{'gene':<8}{'skew':>7}{'Pearson':>9}{'Spearman':>10}"
       f"{'CV R2':>8}{'permP':>8}{'rankCV':>8}{'noADR':>8}{'no-hi r':>9}{'seedSD':>8}")
print(hdr); print("-" * len(hdr))
rows = []
for g in GENES:
    a = X[g].values
    obs = cv_r2(a, yv)
    row = dict(
        gene=g, skew=pd.Series(a).skew(),
        pearson=pearsonr(a, yv)[0], pearson_p=pearsonr(a, yv)[1],
        spearman=spearmanr(a, yv)[0], spearman_p=spearmanr(a, yv)[1],
        cv_r2=obs, perm_p=perm_p(a, yv, obs),
        cv_r2_ranks=cv_r2(rankdata(a), rankdata(yv)),
        cv_r2_no_adrres=cv_r2(a[keep], yv[keep]),
        r_ordinary_lines=pearsonr(a[m], yv[m])[0],
        p_ordinary_lines=pearsonr(a[m], yv[m])[1],
        seed_sd=np.std([cv_r2(a, yv, s) for s in range(SEEDS)]))
    rows.append(row)
    print(f"{g:<8}{row['skew']:>7.2f}{row['pearson']:>9.3f}{row['spearman']:>10.3f}"
          f"{row['cv_r2']:>8.3f}{row['perm_p']:>8.4f}{row['cv_r2_ranks']:>8.3f}"
          f"{row['cv_r2_no_adrres']:>8.3f}{row['r_ordinary_lines']:>9.3f}"
          f"{row['seed_sd']:>8.3f}")

print("""
How to read this:
  rankCV  > CV R2  -> association is monotone, not outlier-driven   (good)
  rankCV  < 0      -> association exists only in the extreme values (bad)
  noADR   > CV R2  -> does not depend on the engineered line        (good)
  no-hi r sign flip-> the effect was never there                    (bad)
""")

pd.DataFrame(rows).to_csv("results_robustness.csv", index=False)

print("=== leave-one-out influence ===")
for g in GENES:
    a = X[g].values
    loo = np.array([pearsonr(np.delete(a, j), np.delete(yv, j))[0]
                    for j in range(len(a))])
    k = int(np.argmin(np.abs(loo)))
    sign_stable = np.all(np.sign(loo) == np.sign(loo[0]))
    print(f"  {g:<8} r range {loo.min():+.3f}..{loo.max():+.3f}   "
          f"most influential: {names[k]:<16} -> {loo[k]:+.3f}   "
          f"sign stable: {sign_stable}")

print("\nWrote results_robustness.csv")
