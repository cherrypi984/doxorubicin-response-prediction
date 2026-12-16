"""
Predict NCI-60 doxorubicin sensitivity (-log10 GI50) from gene expression.

Usage: python 02_model.py [n_permutations]

Why the design looks like this:
  n = 60 cell lines, p ~ 23,000 genes. Three things follow.

  1. Feature selection must run INSIDE each CV fold. Selecting genes on the
     full dataset and then cross-validating leaks the held-out fold into
     selection and inflates R2. This is the standard error in this analysis.
  2. Hyperparameters (how many genes, which model) must also be chosen inside
     the fold, or the reported R2 is the best of many tries rather than an
     honest estimate. Hence nested CV: an inner loop picks the config, the
     outer loop scores it.
  3. An R2 means nothing without a null. With n=60 a useless model can score
     well above 0 by chance, so the permutation test is not optional.
"""

import sys
import numpy as np
import pandas as pd
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.feature_selection import SelectKBest, f_regression
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold, GridSearchCV, cross_val_predict
from sklearn.metrics import r2_score
from scipy.stats import pearsonr, spearmanr

RNG = 0
N_PREFILTER = 5000
N_PERM = int(sys.argv[1]) if len(sys.argv) > 1 else 100

# ---------------- load ----------------
expr = pd.read_csv("data/expression_nci60.csv", index_col=0)      # genes x lines
act = pd.read_csv("data/activity_doxorubicin.csv", index_col=0)   # lines x 1

X = expr.T
y = act.iloc[:, 0]
X.index, y.index = X.index.astype(str), y.index.astype(str)
common = X.index.intersection(y.index)
X, y = X.loc[common], y.loc[common]
X, y = X.loc[y.notna()], y.loc[y.notna()]
X = X.loc[:, X.notna().all()]
print(f"cell lines: {X.shape[0]}   genes: {X.shape[1]}")

# Unsupervised variance prefilter. Safe outside CV because it never sees y.
Xf = X[X.var().nlargest(N_PREFILTER).index]
Xv, yv = Xf.values, y.values

# ---------------- candidate pipelines ----------------
GRID = [
    {"sel__k": [10, 25, 50, 100],
     "mdl": [Ridge()],
     "mdl__alpha": [1, 10, 100, 1000]},
    {"sel__k": [10, 25, 50, 100],
     "mdl": [RandomForestRegressor(n_estimators=300, min_samples_leaf=2,
                                   random_state=RNG, n_jobs=1)],
     "mdl__max_features": ["sqrt", 1.0]},
]
base = Pipeline([("sel", SelectKBest(f_regression)),
                 ("sc", StandardScaler()),
                 ("mdl", Ridge())])

def searcher(seed=RNG):
    return GridSearchCV(base, GRID,
                        cv=KFold(4, shuffle=True, random_state=seed),
                        scoring="r2", n_jobs=-1, refit=True)

# ---------------- nested CV: the headline number ----------------
outer = KFold(5, shuffle=True, random_state=RNG)
pred = cross_val_predict(searcher(), Xv, yv, cv=outer, n_jobs=1)
r2 = r2_score(yv, pred)
print(f"\n=== nested CV (unbiased) ===")
print(f"R2            : {r2:.3f}")
print(f"Pearson r     : {pearsonr(yv, pred)[0]:+.3f}  (p={pearsonr(yv, pred)[1]:.3g})")
print(f"Spearman rho  : {spearmanr(yv, pred)[0]:+.3f}")
print("R2 <= 0 means the model does not beat predicting the mean.")

# ---------------- which config the inner loop prefers ----------------
fitted = searcher().fit(Xv, yv)
best = fitted.best_params_
print(f"\nconfig chosen on full data: {best}")
cvres = pd.DataFrame(fitted.cv_results_)
cvres["model"] = cvres["param_mdl"].astype(str).str.extract(r"^(\w+)")
print("\nbest inner-CV R2 by model family (optimistic - selection on all data):")
print(cvres.groupby("model")["mean_test_score"].max().to_string())

# ---------------- permutation null ----------------
# Null for the FIXED chosen config, not the whole search. Slightly optimistic;
# state that in the README.
fixed = Pipeline(base.steps).set_params(**best)
rng = np.random.default_rng(RNG)
null = np.empty(N_PERM)
for i in range(N_PERM):
    yp = rng.permutation(yv)
    null[i] = r2_score(yp, cross_val_predict(fixed, Xv, yp, cv=outer, n_jobs=-1))
    if (i + 1) % 20 == 0:
        print(f"  permutation {i+1}/{N_PERM}", flush=True)
pval = (np.sum(null >= r2) + 1) / (N_PERM + 1)
print(f"\n=== permutation null (n={N_PERM}) ===")
print(f"null R2 mean {null.mean():+.3f}   95th pct {np.percentile(null,95):+.3f}")
print(f"empirical p   : {pval:.4f}")

# ---------------- descriptive gene ranking ----------------
sel = fitted.best_estimator_.named_steps["sel"]
genes = Xf.columns[sel.get_support()]
mdl = fitted.best_estimator_.named_steps["mdl"]
score = (pd.Series(mdl.feature_importances_, index=genes)
         if hasattr(mdl, "feature_importances_")
         else pd.Series(mdl.coef_, index=genes))
score.sort_values(key=abs, ascending=False).to_csv("results_gene_scores.csv")
print("\ntop 15 genes (DESCRIPTIVE, full-data fit - not validated):")
print(score.sort_values(key=abs, ascending=False).head(15).to_string())

print("\nknown doxorubicin genes, marginal correlation with sensitivity:")
for g in ["ABCB1", "TOP2A", "ABCC1", "ABCG2", "TP53", "SLFN11"]:
    if g in X.columns:
        r, p = pearsonr(X[g].values, yv)
        print(f"  {g:<7} r = {r:+.3f}   p = {p:.3g}")

# ---------------- tissue confounding ----------------
try:
    annot = pd.read_csv("data/cellline_annot.csv", index_col=0)
    tcol = next(c for c in annot.columns
                if "tissue" in c.lower() or "organ" in c.lower())
    tis = annot.loc[[i for i in y.index if i in annot.index], tcol]
    if len(tis) == len(y):
        grp = pd.DataFrame({"tissue": tis.values, "y": yv}).groupby("tissue")["y"]
        ss_b = ((grp.mean() - yv.mean())**2 * grp.size()).sum()
        print(f"\ntissue of origin explains {ss_b/((yv-yv.mean())**2).sum():.1%} "
              f"of variance in sensitivity")
        print("If high, check your gene signature is not just a tissue marker.")
except Exception as e:
    print(f"\n(tissue check skipped: {e})")

pd.DataFrame({"observed": yv, "predicted": pred}, index=y.index) \
  .to_csv("results_cv_predictions.csv")
np.savetxt("results_permutation_null.txt", null)
print("\nWrote results_*.csv / .txt")
