# Predicting Doxorubicin Sensitivity from Gene Expression (NCI-60)

Can a cancer cell line's baseline transcriptome predict how sensitive it is to
**doxorubicin**? Using real data from the NCI's **CellMiner** database, the
answer here is **no** — and the two ways it initially appeared to be *yes* are
the interesting part. One was leakage-free but underpowered; the other was a
genuine-looking correlation produced almost entirely by a cell line that was
engineered to be drug-resistant.

## Headline result

| Model | Features | Cross-validated R² | Permutation p |
|---|---|---|---|
| Genome-wide (nested CV, Ridge vs Random Forest) | 18,042 → 100 selected | 0.003 | 0.075 |
| ABCB1 alone | 1 | 0.170 | ≤ 0.005 |
| Known doxorubicin panel | 6 | 0.152 | ≤ 0.005 |
| Tissue of origin only | 8 | 0.019 | 0.035 |
| Tissue of origin + ABCB1 | 9 | 0.172 | ≤ 0.005 |

All models share the same 5-fold outer split and the same 200-permutation null.
With 200 permutations the smallest resolvable p is 1/201 ≈ 0.005; the targeted
models hit that floor.

![Model comparison](notebooks/fig_model_comparison.png)

Read naively, this says a single literature-chosen gene beats genome-wide
machine learning. **That reading is wrong**, and the robustness checks below are
the point of the project.

## The ABCB1 result does not survive scrutiny

ABCB1 expression across the NCI-60 is strongly right-skewed (skew 2.76): 53 of
60 lines sit near the floor, 7 are high expressers. A Pearson correlation on
data shaped like that can be generated almost entirely by the extreme points.

| Check | Result |
|---|---|
| Pearson r | −0.549 (p = 5.5 × 10⁻⁶) |
| **Spearman rho** | **−0.084 (p = 0.53)** |
| CV R², all 60 lines | +0.170 |
| CV R², dropping NCI/ADR-RES | +0.067 |
| CV R², dropping all 7 high expressers (n = 53) | −0.032 |
| CV R², rank-transformed | −0.066 |
| Pearson r among the 53 ordinary lines | **+0.108 (p = 0.44)** — sign flips |

![ABCB1 association](notebooks/fig_abcb1_scatter.png)

A large Pearson r beside a near-zero Spearman rho is the signature of an
association carried by outliers rather than by a monotone trend. Removing the
high expressers does not weaken the effect — it **reverses its sign** and leaves
it non-significant.

### Why NCI/ADR-RES invalidates the comparison

The single most influential point is **OV:NCI/ADR-RES** (ABCB1 z = 4.11,
sensitivity z = −4.45). Dropping that one line alone moves r from −0.549 to
−0.301.

NCI/ADR-RES is an adriamycin-resistant line derived from OVCAR-8 that
overexpresses MDR1 / P-glycoprotein, and it was added to the NCI-60 panel
precisely *because* it is a multidrug-resistance model. It is also an
ICLAC-registered misidentified line: it was labelled MCF-7/ADR for years and
assumed to be a breast line before DNA fingerprinting showed otherwise.

- Liscovitch & Ravid (2007), *Cancer Lett* 245:350–2 — [PMID 16504380](https://pubmed.ncbi.nlm.nih.gov/16504380/)
- [NCI DTP statement on NCI/ADR-RES](https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm)
- [Cellosaurus CVCL_1452](https://www.cellosaurus.org/CVCL_1452)

Using an artificially drug-selected line to test whether expression predicts
drug sensitivity is circular. That line exists *because* somebody selected it
for exactly the ABCB1-resistance relationship the model is being credited with
discovering.

## Conclusion

**Baseline expression does not predict doxorubicin sensitivity across the
NCI-60**, by either route tested:

- **Genome-wide modelling fails outright.** R² = 0.003 sits inside its own
  permutation null (null mean −0.156, 95th percentile +0.018; p = 0.075).
- **The single-gene model only appears to work.** Its apparent R² = 0.170 is
  produced by 7 outlying lines and above all by one engineered resistance model.
  Among the 53 ordinary lines there is no association (r = +0.108, p = 0.44).
- **Tissue of origin is not the explanation either.** Tissue alone reaches only
  R² = 0.019, and adding it to ABCB1 changes nothing (0.172 vs 0.170). The
  confound here is outlier leverage, not lineage.

The useful finding is methodological: at n = 60 with p ≈ 18,000, cross-validated
R² and a permutation p-value are **not sufficient** to establish a result.
Both targeted models cleared the permutation null at p ≤ 0.005 and both are
artefacts. Influence and rank-based checks were what caught it.

## Data

- **Source:** CellMiner / NCI Developmental Therapeutics Program, accessed
  through the `rcellminer` and `rcellminerData` Bioconductor packages — no
  manual downloads, so the export reproduces in one command.
- **Drug:** doxorubicin, **NSC 123127**. CellMiner lists several matching
  compounds; 123127 is the standard entry in the CellMiner literature. NSC
  759155 is also labelled "Doxorubicin", and the rest (aldoxorubicin,
  morpholinodoxorubicin, deoxydoxorubicin and others) are analogues and are
  **not** interchangeable.
- **Response:** drug activity z-score. Higher = more sensitive. All 60 lines
  have a value.
- **Expression:** CellMiner `exp` matrix — 5-platform composite microarray
  z-scores, 25,040 genes; **18,042 × 60** after dropping genes with missing
  values.
- CellMiner also ships RNA-seq (`xsq`, log2 FPKM+1). Microarray was used because
  it is the five-platform composite; repeating on `xsq` is listed under
  extensions.

## Method

n = 60, p = 18,042. Every decision follows from that.

1. **Unsupervised variance prefilter** to the top 5,000 genes. It never sees the
   response, so it is safe outside cross-validation.
2. **Nested cross-validation.** An inner 4-fold loop chooses the gene count
   (F-test, k ∈ 10–100) and the model (ridge or random forest, with
   hyperparameters); an outer 5-fold loop scores it. Selecting genes on the full
   dataset and then cross-validating leaks the held-out fold into selection and
   inflates R² — the most common error in this analysis.
3. **Permutation testing.** 200 shuffles of the response through the identical
   procedure, because at n = 60 a signal-free model routinely posts a positive
   R² by chance.
4. **Targeted comparison** — small models from published doxorubicin biology
   (ABCB1 as the efflux transporter, TOP2A as the molecular target, SLFN11 as a
   DNA-damage marker), specified from the literature rather than chosen by
   inspecting this dataset, and scored on the same folds.
5. **Robustness checks** — Spearman, leave-one-out influence, outlier exclusion,
   rank transformation, and CV-seed stability. This is the step that overturned
   the result.

## Supporting observations

Marginal correlations with sensitivity:

| Gene | r | p | Expected direction |
|---|---|---|---|
| ABCB1 | −0.549 | 5.5 × 10⁻⁶ | efflux pump → resistance ✓ (but see above) |
| TOP2A | +0.383 | 0.0025 | molecular target → sensitivity ✓ |
| SLFN11 | +0.292 | 0.024 | DNA-damage response ✓ |
| ABCC1 | −0.152 | 0.247 | not significant |
| ABCG2 | +0.099 | 0.453 | not significant |
| TP53 | +0.058 | 0.658 | not significant |

TOP2A and SLFN11 have not been put through the same influence analysis as ABCB1
and should be treated as unverified.

The genome-wide model's top-ranked features included several pseudogenes and
uncharacterised loci (MRPS7P2, KRT16P1, LOC400036, RPL23AP14) — the signature of
a model fitting noise.

CV R² for the ABCB1 model across 20 different CV seeds: mean 0.160, **sd 0.038**,
range 0.072–0.242. A single reported R² from one split is not a stable quantity
at this sample size.

## Project history

**June 2026 — v1.** Pipeline built against synthetic demo data with an injected
signal. The headline figure then (R² ≈ 0.29) described the simulation, not the
drug, and has been removed.

**December 2026 — v2, this version.** Rebuilt on real CellMiner data and
re-examined from scratch:

- **Real data**, pulled programmatically through `rcellminer`.
- **Fixed a leakage bug.** v1 selected features on the full dataset and then
  cross-validated. Selection and tuning now run inside the folds.
- **Added a null distribution.** v1 reported an R² with nothing to compare it to.
- **Benchmarked the model choice** instead of assuming Random Forest.
- **Tested tissue of origin** as a confounder.
- **Added influence and rank-based robustness checks** — and these overturned
  the headline. The single-gene result that cleared the permutation null at
  p ≤ 0.005 turned out to be an artefact of one engineered cell line. Without
  this step the project would have reported a false positive with a
  respectable-looking p-value attached.

v1 numbers should not be cited; they remain in git history only.

## Limitations

- n = 60 is small. CV R² at this size has an sd of ~0.04 across splits.
- The permutation null for the genome-wide model covers the configuration chosen
  by the inner loop, not the whole model search, so that p is mildly optimistic.
  It is non-significant regardless.
- Baseline expression only — nothing here speaks to transcriptional response
  after drug exposure.
- Cell lines are not patients: no microenvironment, no immune system, no
  pharmacokinetics.
- The NCI-60 contains deliberately drug-selected derivatives. Any drug-response
  analysis on this panel should check whether such lines are driving the result.
- A null result is not proof of no effect. It bounds what this panel can support.

## Running it

```bash
# 1. Export real CellMiner data (R; once, ~382 MB package download)
#    In R: options(timeout = 3600)
#          BiocManager::install(c("rcellminer", "rcellminerData"))
#          setwd("<repo root>"); source("src/01_export_cellminer.R", echo = TRUE)

pip install -r requirements.txt

python src/02_model.py 200          # genome-wide nested CV + permutation null
python src/03_targeted_models.py 200 # targeted model comparison
python src/05_robustness.py          # influence / rank / stability checks
python src/04_figures.py             # regenerate figures
```

Run from the repo root — the scripts read `data/` relative to the working
directory. The exported CSVs are gitignored and regenerate in seconds.

## Repo structure

```
src/01_export_cellminer.R      CellMiner -> CSV (expression, activity, tissue)
src/02_model.py                genome-wide nested CV + permutation null
src/03_targeted_models.py      ABCB1 / known-panel / tissue comparison
src/05_robustness.py           influence, rank, and stability checks
src/04_figures.py              regenerates all figures
data/                          exported CSVs (gitignored, regenerable)
results_cv_predictions.csv     observed vs cross-validated predictions
results_gene_scores.csv        genome-wide gene ranking (descriptive only)
results_permutation_null.txt   null R2 distribution
results_targeted_models.csv    targeted model comparison
results_robustness.csv         robustness check summary
notebooks/fig_*.png            figures
```

## Possible extensions

- Rerun with drug-selected derivatives excluded from the panel up front, and ask
  whether any gene predicts sensitivity among unselected lines.
- Apply the same influence analysis to TOP2A and SLFN11, which have not yet been
  checked.
- Repeat on CellMiner's RNA-seq matrix (`xsq`) to rule out a platform artefact.
- Move to GDSC (~900 cell lines), where n may finally support multivariate
  modelling, and test whether genome-wide methods overtake single-gene models
  as n grows.
- Sweep many NCI-60 drugs and ask how often an apparent single-gene predictor is
  traceable to a handful of high-leverage lines.
