"""
Does the ABCB1 result survive scrutiny? (Short answer: no.)

03_targeted_models.py found ABCB1 alone reaching CV R2 = 0.170. ABCB1
expression across the NCI-60 is strongly right-skewed: most lines sit near the
floor and a handful are high expressers. A Pearson correlation on data shaped
like that can be produced almost entirely by the few extreme points, so it has
to be checked rather than assumed.

The decisive case is NCI/ADR-RES. It is an adriamycin-resistant line derived
from OVCAR-8, deliberately included in the NCI-60 as a multidrug-resistance
model because it overexpresses MDR1/P-glycoprotein (ABCB1). It is also an
ICLAC-registered misidentified line: it was long labelled MCF-7/ADR and
believed to be a breast line.
  Liscovitch & Ravid (2007) Cancer Lett 245:350-2  PMID 16504380
  https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm
  Cellosaurus CVCL_1452

Including an artificially drug-selected line when asking "does expression
predict sensitivity" is circular: that line exists because it was selected to
have exactly this expression-resistance relationship.

Usage: python src/05_robustness.py
"""

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, rankdata
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score

GENE = "ABCB1"
HIGH = 1.0          # z-score threshold for "high expresser"
SEEDS = 20

expr = pd.read_csv("data/expression_nci60.csv", index_col=0)
act = pd.read_csv("data/activity_doxorubicin.csv", index_col=0)
X = expr.T
y = act.iloc[:, 0]
X.index, y.index = X.index.astype(str), y.index.astype(str)
c = X.index.intersection(y.index)
X, y = X.loc[c], y.loc[c]
X, y = X.loc[y.notna()], y.loc[y.notna()]
X = X.loc[:, X.notna().all()]
a, yv, names = X[GENE].values, y.values, np.array(y.index)

def cv_r2(xx, yy, seed=0):
    return r2_score(yy, cross_val_predict(
        LinearRegression(), np.asarray(xx).reshape(-1, 1), yy,
        cv=KFold(5, shuffle=True, random_state=seed)))

print(f"=== {GENE} expression distribution (n={len(a)}) ===")
print(f"min {a.min():.2f}  median {np.median(a):.2f}  max {a.max():.2f}  "
      f"skew {pd.Series(a).skew():.2f}")
print(f"lines with {GENE} > {HIGH}: {(a > HIGH).sum()}")
print(f"  {', '.join(sorted(names[a > HIGH]))}")

print(f"\n=== correlation: parametric vs rank-based ===")
pr, pp = pearsonr(a, yv)
sr, sp = spearmanr(a, yv)
print(f"Pearson   r   = {pr:+.3f}   p = {pp:.2e}")
print(f"Spearman  rho = {sr:+.3f}   p = {sp:.3f}")
print("A large Pearson r with a near-zero Spearman rho means the association")
print("is carried by extreme values, not by a monotone trend across the panel.")

print(f"\n=== leave-one-out influence on Pearson r ===")
loo = np.array([pearsonr(np.delete(a, j), np.delete(yv, j))[0]
                for j in range(len(a))])
w = int(np.argmax(loo))
print(f"range {loo.min():+.3f} to {loo.max():+.3f}")
print(f"single most influential line: {names[w]}  "
      f"(drop it and r goes {pr:+.3f} -> {loo[w]:+.3f})")

print(f"\n=== does the model survive? ===")
m = a <= HIGH
i_top = int(np.argmax(a))
rows = [
    ("all lines", cv_r2(a, yv), len(a)),
    (f"drop {names[i_top]}", cv_r2(np.delete(a, i_top), np.delete(yv, i_top)),
     len(a) - 1),
    (f"drop all {GENE} > {HIGH}", cv_r2(a[m], yv[m]), int(m.sum())),
    ("rank-transformed", cv_r2(rankdata(a), rankdata(yv)), len(a)),
]
for label, v, n in rows:
    print(f"  CV R2 {label:<28} n={n:<3} {v:+.3f}")

print(f"\nexcluding {GENE} > {HIGH} (n={m.sum()}):")
print(f"  Pearson  r   = {pearsonr(a[m], yv[m])[0]:+.3f}  "
      f"p = {pearsonr(a[m], yv[m])[1]:.3f}")
print(f"  Spearman rho = {spearmanr(a[m], yv[m])[0]:+.3f}  "
      f"p = {spearmanr(a[m], yv[m])[1]:.3f}")

seeds = np.array([cv_r2(a, yv, s) for s in range(SEEDS)])
print(f"\n=== CV R2 stability across {SEEDS} CV seeds ===")
print(f"mean {seeds.mean():.3f}  sd {seeds.std():.3f}  "
      f"range {seeds.min():.3f} to {seeds.max():.3f}")
print("A single reported R2 from one split is not a stable quantity at n=60.")

pd.DataFrame(rows, columns=["analysis", "cv_r2", "n"]).to_csv(
    "results_robustness.csv", index=False)
print("\nWrote results_robustness.csv")
