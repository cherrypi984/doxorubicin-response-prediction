"""
Does a small, literature-motivated gene set beat the genome-wide pipeline?

With n=60 and p~18,000 the genome-wide model does not generalize (02_model.py).
This asks whether the problem is the data or the method, by scoring several
models under the SAME outer CV folds:

  A. ABCB1 alone                - one gene, chosen from prior literature
  B. Known doxorubicin panel    - ABCB1, TOP2A, SLFN11, ABCC1, ABCG2, TP53
  C. Tissue of origin only      - confounder baseline
  D. Tissue + ABCB1             - does ABCB1 add anything beyond tissue?

Important: A and B are specified from published doxorubicin biology (efflux
transporters, the topoisomerase II target, SLFN11 as a DNA-damage response
marker), NOT selected on this dataset. That is what makes them a fair
comparison rather than leakage.

Usage: python src/03_targeted_models.py [n_permutations]
"""

import sys
import numpy as np
import pandas as pd
from sklearn.linear_model import LinearRegression, RidgeCV
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score
from scipy.stats import pearsonr

RNG = 0
N_PERM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
PANEL = ["ABCB1", "TOP2A", "SLFN11", "ABCC1", "ABCG2", "TP53"]

expr = pd.read_csv("data/expression_nci60.csv", index_col=0)
act = pd.read_csv("data/activity_doxorubicin.csv", index_col=0)
X = expr.T
y = act.iloc[:, 0]
X.index, y.index = X.index.astype(str), y.index.astype(str)
common = X.index.intersection(y.index)
X, y = X.loc[common], y.loc[common]
X, y = X.loc[y.notna()], y.loc[y.notna()]
X = X.loc[:, X.notna().all()]
yv = y.values
print(f"cell lines: {len(yv)}   genes: {X.shape[1]}")

# tissue design matrix
try:
    ann = pd.read_csv("data/cellline_annot.csv", index_col=0)
    tcol = next(c for c in ann.columns if c.lower().startswith("tissue")
                or "tissue" in c.lower())
    tissue = ann.loc[X.index, tcol]
    T = pd.get_dummies(tissue, drop_first=True).astype(float)
    T.index = X.index
    print(f"tissue groups: {tissue.nunique()}")
except Exception as e:
    T = None
    print(f"(tissue unavailable: {e})")

cv = KFold(5, shuffle=True, random_state=RNG)

def ridge():
    return Pipeline([("sc", StandardScaler()),
                     ("m", RidgeCV(alphas=np.logspace(-2, 4, 40)))])

def evaluate(name, M, model_fn):
    M = np.asarray(M, dtype=float)
    pred = cross_val_predict(model_fn(), M, yv, cv=cv)
    r2 = r2_score(yv, pred)
    rng = np.random.default_rng(RNG)
    null = np.array([
        r2_score(yp := rng.permutation(yv),
                 cross_val_predict(model_fn(), M, yp, cv=cv))
        for _ in range(N_PERM)])
    p = (np.sum(null >= r2) + 1) / (N_PERM + 1)
    print(f"{name:<28} p_feat={M.shape[1]:>3}  CV R2={r2:>7.3f}  "
          f"null_mean={null.mean():>7.3f}  p={p:.4f}")
    return {"model": name, "n_features": M.shape[1], "cv_r2": r2,
            "null_mean": null.mean(), "p_value": p}

print(f"\nAll models share the same 5-fold outer CV. {N_PERM} permutations each.\n")
rows = []

if "ABCB1" in X.columns:
    rows.append(evaluate("A. ABCB1 alone", X[["ABCB1"]],
                         lambda: LinearRegression()))

have = [g for g in PANEL if g in X.columns]
missing = [g for g in PANEL if g not in X.columns]
if missing:
    print(f"(panel genes not in matrix: {missing})")
rows.append(evaluate(f"B. Known panel ({len(have)} genes)", X[have], ridge))

if T is not None:
    rows.append(evaluate("C. Tissue only", T, ridge))
    if "ABCB1" in X.columns:
        TA = pd.concat([T, X[["ABCB1"]]], axis=1)
        rows.append(evaluate("D. Tissue + ABCB1", TA, ridge))

out = pd.DataFrame(rows)
out.to_csv("results_targeted_models.csv", index=False)

print("\nmarginal correlations (whole dataset, for reference):")
for g in PANEL:
    if g in X.columns:
        r, p = pearsonr(X[g].values, yv)
        print(f"  {g:<7} r = {r:+.3f}   p = {p:.3g}")

print("\nCompare these to the genome-wide nested-CV R2 from 02_model.py.")
print("A simple model scoring higher is the result, not a failure of the pipeline.")
