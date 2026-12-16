# Predicting Doxorubicin Sensitivity from Gene Expression (NCI-60)

Can a cancer cell line's baseline transcriptome predict its sensitivity to
**doxorubicin**? Using real data from the NCI's **CellMiner** database, this
project finds that the largest and most statistically significant effect in the
analysis is an artefact, and that a much smaller one is real.

**The headline is methodological: cross-validation and a permutation null were
not enough to tell them apart.** Both cleared p ≤ 0.005. Influence and
rank-based diagnostics were what separated the signal from the artefact.

## Results

| Model | Features | CV R² | Permutation p |
|---|---|---|---|
| Genome-wide (nested CV, Ridge vs Random Forest) | 18,042 → 100 selected | 0.003 | 0.075 |
| ABCB1 alone | 1 | **0.170** | ≤ 0.005 |
| Known doxorubicin panel | 6 | 0.152 | ≤ 0.005 |
| Tissue of origin only | 8 | 0.019 | 0.035 |
| Tissue of origin + ABCB1 | 9 | 0.172 | ≤ 0.005 |

![Model comparison](notebooks/fig_model_comparison.png)

Genome-wide modelling fails outright — R² = 0.003 sits inside its own
permutation null (null mean −0.156, 95th percentile +0.018).

![Permutation null](notebooks/fig_permutation_null.png)

Read naively, the table says a single literature-chosen gene beats genome-wide
machine learning. **That reading is wrong.**

## The robustness battery

Each candidate gene was put through the same checks: rank correlation,
leave-one-out influence, outlier exclusion, rank-transformed CV, and CV-seed
stability.

| Gene | Skew | Pearson | Spearman | CV R² | Rank CV R² | Drop NCI/ADR-RES | r among 53 ordinary lines |
|---|---|---|---|---|---|---|---|
| **ABCB1** | +2.76 | **−0.549** | −0.084 | **0.170** | **−0.066** | 0.067 | +0.108 (p = 0.44) |
| TOP2A | −0.37 | +0.383 | +0.287 | 0.021 | 0.034 | 0.004 | +0.328 |
| **SLFN11** | +0.33 | +0.292 | **+0.373** | 0.055 | **+0.113** | **0.113** | **+0.465 (p = 0.0005)** |

How to read it:

- **Rank CV R² above the raw CV R²** means the association is monotone across
  the panel rather than produced by extreme values. SLFN11 goes up; ABCB1 goes
  negative.
- **Dropping NCI/ADR-RES** should not matter. ABCB1 loses 60% of its R²; SLFN11
  gains.
- **Restricting to ordinary lines** should not flip a sign. ABCB1 flips from
  −0.549 to +0.108 and loses significance; SLFN11 strengthens to +0.465.

![ABCB1 vs SLFN11](notebooks/fig_abcb1_vs_slfn11.png)

### Why ABCB1 fails

ABCB1 expression is strongly right-skewed: 53 of 60 lines sit near the floor
and 7 are high expressers. The single most influential line is
**OV:NCI/ADR-RES** (ABCB1 z = 4.11, sensitivity z = −4.45); dropping it alone
moves r from −0.549 to −0.301.

NCI/ADR-RES is an adriamycin-resistant line derived from OVCAR-8 that
overexpresses MDR1 / P-glycoprotein, and it was added to the NCI-60 *because* it
is a multidrug-resistance model. It is also an ICLAC-registered misidentified
line: it was labelled MCF-7/ADR for years and assumed to be a breast line until
DNA fingerprinting showed otherwise.

- Liscovitch & Ravid (2007), *Cancer Lett* 245:350–2 — [PMID 16504380](https://pubmed.ncbi.nlm.nih.gov/16504380/)
- [NCI DTP statement on NCI/ADR-RES](https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm)
- [Cellosaurus CVCL_1452](https://www.cellosaurus.org/CVCL_1452)

Testing whether ABCB1 expression predicts doxorubicin resistance using a line
that was *selected* for ABCB1-mediated doxorubicin resistance is circular.

The remaining six high expressers are not engineered, but they are not neutral
either — three of the eight renal lines are in that group, and renal carcinoma
constitutively overexpresses P-glycoprotein. The high-ABCB1 tail is one
engineered line plus a lineage effect, which is why the association does not
generalise.

| Line | ABCB1 z | Tissue |
|---|---|---|
| OV:NCI/ADR-RES | +4.11 | ovarian — *engineered MDR model* |
| CO:HCT-15 | +3.12 | colon |
| RE:CAKI-1 | +2.35 | renal |
| RE:UO-31 | +2.09 | renal |
| ME:SK-MEL-5 | +1.58 | melanoma |
| LC:EKVX | +1.33 | lung |
| RE:A498 | +1.18 | renal |

### Why SLFN11 holds

SLFN11 passes every check, and its effect *strengthens* under each one. It also
reproduces an established finding: Zoppoli et al. used this same NCI-60 panel to
show SLFN11 expression correlates with response to topoisomerase I and II
inhibitors, alkylating agents and DNA synthesis inhibitors. Doxorubicin is a
topoisomerase II inhibitor — exactly that class.

- Zoppoli et al. (2012), *PNAS* 109:15030–5 — [PMID 22927417](https://pubmed.ncbi.nlm.nih.gov/22927417/)
- Shee et al. (2019), *PLoS ONE* 14:e0224267 — SLFN11 as the only transcript
  correlated with DNA-damaging-agent sensitivity across three independent
  cell-line datasets

This was not selected by inspecting the correlation table; SLFN11 was in the
a priori panel as a DNA-damage response marker before any of these checks ran.

## Conclusion

- **Genome-wide modelling does not work at this sample size.** R² = 0.003,
  inside its own null. Its top-ranked features included pseudogenes and
  uncharacterised loci (MRPS7P2, KRT16P1, LOC400036, RPL23AP14) — the signature
  of fitting noise.
- **The largest apparent effect, ABCB1, is an artefact** of one engineered cell
  line plus a renal lineage effect. It would have been reported as the project's
  main finding on the strength of CV R² = 0.170 and p ≤ 0.005.
- **SLFN11 is a genuine association** (ρ = +0.373, p = 0.003; r = +0.465,
  p = 0.0005 among ordinary lines), modest in absolute terms and consistent with
  published NCI-60 biology.
- **Effect size and p-value did not rank these correctly.** ABCB1 had the larger
  effect and the smaller p-value and was wrong. The diagnostics that separated
  them cost a few lines of code and are not standard practice in undergraduate
  ML pipelines.

## Data

- **Source:** CellMiner / NCI Developmental Therapeutics Program, via the
  `rcellminer` and `rcellminerData` Bioconductor packages — no manual downloads.
- **Drug:** doxorubicin, **NSC 123127**. CellMiner lists several matching
  compounds; 123127 is the standard entry. NSC 759155 is also labelled
  "Doxorubicin"; the rest (aldoxorubicin, morpholinodoxorubicin,
  deoxydoxorubicin) are analogues and are **not** interchangeable.
- **Response:** activity z-score, higher = more sensitive. All 60 lines present.
- **Expression:** CellMiner `exp`, the 5-platform composite microarray z-scores
  — 25,040 genes, **18,042 × 60** after dropping genes with missing values.
- CellMiner also ships RNA-seq (`xsq`); repeating on it is listed under extensions.

## Method

n = 60, p = 18,042. Every decision follows from that.

1. **Unsupervised variance prefilter** to 5,000 genes — never sees the response,
   so it is safe outside cross-validation.
2. **Nested cross-validation.** Inner 4-fold loop picks gene count (F-test,
   k ∈ 10–100) and model (ridge or random forest); outer 5-fold loop scores it.
   Selecting genes on the full dataset and then cross-validating leaks the
   held-out fold into selection and inflates R².
3. **Permutation testing**, 200 shuffles through the identical procedure.
4. **Targeted models** from published doxorubicin biology (ABCB1 efflux
   transporter, TOP2A target, SLFN11 DNA-damage marker), specified in advance.
5. **Robustness battery** — the step that reversed the conclusion.

CV R² for the ABCB1 model across 20 CV seeds: mean 0.160, **sd 0.038**. A single
R² from one split is not a stable quantity at n = 60.

## Project history

**June 2026 — v1.** Built against synthetic demo data with an injected signal.
The headline then (R² ≈ 0.29) described the simulation, not the drug, and has
been removed.

**December 2026 — v2.** Rebuilt on real CellMiner data:

- Real data via `rcellminer`, reproducible in one command.
- **Fixed a leakage bug** — v1 selected features outside the CV folds.
- **Added a permutation null** — v1 reported an R² with nothing to compare to.
- **Benchmarked the model choice** instead of assuming Random Forest.
- **Tested tissue of origin** as a confounder.
- **Added influence and rank-based checks — and these overturned the headline.**
  The single-gene result that cleared the permutation null at p ≤ 0.005 was an
  artefact of one engineered cell line. Without this step the project would have
  reported a false positive with a respectable p-value attached.

v1 numbers should not be cited; they remain in git history only.

## Limitations

- n = 60 is small; CV R² has sd ≈ 0.04 across splits.
- The genome-wide permutation null covers the configuration chosen by the inner
  loop, not the whole search, so that p is mildly optimistic. Non-significant
  regardless.
- Baseline expression only — nothing here speaks to response after exposure.
- Cell lines are not patients: no microenvironment, immune system or
  pharmacokinetics.
- The NCI-60 contains deliberately drug-selected derivatives. Any drug-response
  analysis on this panel should check whether they drive the result.
- SLFN11's effect is real but modest (CV R² ≈ 0.11 on ranks). It is an
  association, not a deployable predictor.

## Running it

```bash
# 1. Export real CellMiner data (R; once, ~382 MB package download)
#    In R: options(timeout = 3600)
#          BiocManager::install(c("rcellminer", "rcellminerData"))
#          setwd("<repo root>"); source("src/01_export_cellminer.R", echo = TRUE)

pip install -r requirements.txt

python src/02_model.py 200           # genome-wide nested CV + permutation null
python src/03_targeted_models.py 200 # targeted model comparison
python src/05_robustness.py          # robustness battery
python src/04_figures.py             # regenerate figures
```

Run from the repo root. Exported CSVs are gitignored and regenerate in seconds.

## Repo structure

```
src/01_export_cellminer.R      CellMiner -> CSV (expression, activity, tissue)
src/02_model.py                genome-wide nested CV + permutation null
src/03_targeted_models.py      ABCB1 / known-panel / tissue comparison
src/05_robustness.py           rank, influence, exclusion, stability checks
src/04_figures.py              regenerates all figures
data/                          exported CSVs (gitignored, regenerable)
results_*.csv / .txt           predictions, gene scores, nulls, robustness table
notebooks/fig_*.png            figures
```

## Possible extensions

- Exclude drug-selected derivatives from the panel up front and rerun everything.
- Repeat on CellMiner's RNA-seq matrix (`xsq`) to rule out a platform artefact.
- Test SLFN11 against other topoisomerase II inhibitors in the panel — it should
  generalise across the drug class if the association is mechanistic.
- Move to GDSC (~900 lines), where n may support multivariate modelling, and ask
  whether genome-wide methods overtake single-gene models as n grows.
- Sweep many NCI-60 drugs and quantify how often an apparent single-gene
  predictor traces to a handful of high-leverage lines.
