"""
Regenerate repo figures from REAL CellMiner results.
Run after 02_model.py and 03_targeted_models.py.

Usage: python src/04_figures.py
Writes PNGs into notebooks/.
"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict
from sklearn.metrics import r2_score
from scipy.stats import pearsonr
import os

BLUE, ORANGE, TEXT, MUTED, GRID = "#257de0", "#f47230", "#191919", "#666666", "#e3e3e3"
plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 150, "savefig.bbox": "tight",
    "font.size": 10, "text.color": TEXT,
    "axes.labelcolor": TEXT, "axes.edgecolor": GRID, "axes.linewidth": 1,
    "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white",
})
OUT = "notebooks"
os.makedirs(OUT, exist_ok=True)

expr = pd.read_csv("data/expression_nci60.csv", index_col=0)
act = pd.read_csv("data/activity_doxorubicin.csv", index_col=0)
X = expr.T; y = act.iloc[:, 0]
X.index, y.index = X.index.astype(str), y.index.astype(str)
c = X.index.intersection(y.index); X, y = X.loc[c], y.loc[c]
X, y = X.loc[y.notna()], y.loc[y.notna()]
X = X.loc[:, X.notna().all()]
yv = y.values
cv = KFold(5, shuffle=True, random_state=0)

# ---------- Fig 1: model comparison ----------
tm = pd.read_csv("results_targeted_models.csv")
gw = pd.read_csv("results_cv_predictions.csv", index_col=0)
gw_r2 = r2_score(gw["observed"], gw["predicted"])
null = np.loadtxt("results_permutation_null.txt")

rows = [("Genome-wide ML\n(18,042 genes)", gw_r2)] + \
       [(r["model"].split(". ", 1)[-1], r["cv_r2"]) for _, r in tm.iterrows()]
labels = [a for a, _ in rows][::-1]
vals = [b for _, b in rows][::-1]

fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.barh(labels, vals, color=BLUE, height=0.6)
ax.axvline(np.percentile(null, 95), color=MUTED, ls="--", lw=1.5)
ax.text(np.percentile(null, 95), len(vals) - 0.3,
        "  95th pct of\n  permutation null", color=MUTED, fontsize=8, va="top")
span = max(vals) - min(0, min(vals))
for i, v in enumerate(vals):
    off = span * 0.015
    ax.text(v + off if v >= 0 else v - off, i, f"{v:.3f}",
            va="center", ha="left" if v >= 0 else "right",
            fontsize=9, color=TEXT,
            bbox=dict(boxstyle="square,pad=0.15", fc="white", ec="none"))
ax.set_xlabel("Cross-validated R²  (same 5-fold split for every model)")
ax.set_title("One literature-chosen gene outperforms genome-wide modelling",
             fontsize=11, loc="left", pad=12)
ax.set_xlim(min(0, min(vals)) - span * 0.12, max(vals) + span * 0.18)
ax.grid(axis="x", color=GRID, lw=0.8); ax.set_axisbelow(True)
fig.savefig(f"{OUT}/fig_model_comparison.png"); plt.close(fig)

# ---------- Fig 2: ABCB1 (artefact) vs SLFN11 (robust) ----------
from scipy.stats import spearmanr, rankdata
hi = X["ABCB1"].values > 1.0
names = np.array(X.index)
k_adr = int(np.argmax(X["ABCB1"].values))

fig, axes = plt.subplots(2, 2, figsize=(10.6, 8.4))
for row, (g, verdict) in enumerate([("ABCB1", "fails every robustness check"),
                                    ("SLFN11", "passes every robustness check")]):
    xv = X[g].values
    r, p = pearsonr(xv, yv)
    rho, prho = spearmanr(xv, yv)

    ax = axes[row, 0]
    ax.scatter(xv[~hi], yv[~hi], s=40, color=BLUE, alpha=0.75,
               edgecolor="white", linewidth=1.1,
               label=f"ABCB1 \u2264 1.0  (n={(~hi).sum()})")
    ax.scatter(xv[hi], yv[hi], s=50, color=ORANGE, alpha=0.9,
               edgecolor="white", linewidth=1.1,
               label=f"ABCB1 > 1.0  (n={hi.sum()})")
    xs = np.linspace(xv.min(), xv.max(), 50)
    ax.plot(xs, np.polyval(np.polyfit(xv, yv, 1), xs), color=TEXT, lw=2, alpha=0.6)
    if g == "ABCB1":
        ax.annotate("NCI/ADR-RES\nengineered for doxorubicin\nresistance; drop it and\nr falls to \u22120.30",
                    xy=(xv[k_adr], yv[k_adr]), xytext=(xv[k_adr] - 2.5, yv[k_adr] + 0.9),
                    fontsize=8, color=TEXT,
                    arrowprops=dict(arrowstyle="->", color=MUTED, lw=1.2))
    ax.set_xlabel(f"{g} expression (z-score)")
    ax.set_ylabel("Doxorubicin sensitivity (z-score)")
    ax.set_title(f"{g} \u2014 raw:  r = {r:+.3f}, p = {p:.1e}",
                 fontsize=10, loc="left", pad=8)
    if row == 0:
        ax.legend(frameon=False, fontsize=8, loc="lower left")
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)

    ax = axes[row, 1]
    rx, ry = rankdata(xv), rankdata(yv)
    ax.scatter(rx[~hi], ry[~hi], s=40, color=BLUE, alpha=0.75,
               edgecolor="white", linewidth=1.1)
    ax.scatter(rx[hi], ry[hi], s=50, color=ORANGE, alpha=0.9,
               edgecolor="white", linewidth=1.1)
    ax.plot(np.sort(rx), np.polyval(np.polyfit(rx, ry, 1), np.sort(rx)),
            color=TEXT, lw=2, alpha=0.6)
    ax.set_xlabel(f"{g} expression (rank)")
    ax.set_ylabel("Doxorubicin sensitivity (rank)")
    ax.set_title(f"{g} \u2014 ranks:  rho = {rho:+.3f}, p = {prho:.3f}  \u2014 {verdict}",
                 fontsize=10, loc="left", pad=8)
    ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)

fig.suptitle("The largest effect was the artefact: ABCB1 vanishes on ranks, SLFN11 strengthens",
             fontsize=12, x=0.02, ha="left", y=1.0)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_abcb1_vs_slfn11.png"); plt.close(fig)

# ---------- Fig 3: permutation null ----------
fig, ax = plt.subplots(figsize=(6.2, 3.6))
ax.hist(null, bins=30, color=GRID, edgecolor=MUTED, linewidth=0.6)
ax.axvline(gw_r2, color=BLUE, lw=2.5)
ax.text(gw_r2, ax.get_ylim()[1] * 0.92, f"  observed\n  R² = {gw_r2:.3f}",
        color=BLUE, fontsize=9, va="top")
ax.set_xlabel("R² under permuted response")
ax.set_ylabel("permutations")
ax.set_title("Genome-wide model sits inside its own null distribution",
             fontsize=11, loc="left", pad=12)
ax.grid(axis="y", color=GRID, lw=0.8); ax.set_axisbelow(True)
fig.savefig(f"{OUT}/fig_permutation_null.png"); plt.close(fig)

# ---------- Fig 4: observed vs predicted, ABCB1 model ----------
pred = cross_val_predict(LinearRegression(), X[[g]].values, yv, cv=cv)
fig, ax = plt.subplots(figsize=(4.8, 4.6))
lim = [min(yv.min(), pred.min()) - 0.2, max(yv.max(), pred.max()) + 0.2]
ax.plot(lim, lim, color=MUTED, ls="--", lw=1.2)
ax.scatter(yv, pred, s=42, color=BLUE, alpha=0.75, edgecolor="white", linewidth=1.2)
ax.set_xlim(lim); ax.set_ylim(lim)
ax.set_xlabel("Observed sensitivity (z-score)")
ax.set_ylabel("Cross-validated prediction")
ax.set_title(f"{g}-only model\nCV R² = {r2_score(yv, pred):.3f}",
             fontsize=11, loc="left", pad=12)
ax.grid(color=GRID, lw=0.8); ax.set_axisbelow(True)
fig.savefig(f"{OUT}/fig_observed_vs_predicted.png"); plt.close(fig)

print("wrote:")
for f in ["fig_model_comparison", "fig_abcb1_vs_slfn11",
          "fig_permutation_null", "fig_observed_vs_predicted"]:
    print(f"  {OUT}/{f}.png")
