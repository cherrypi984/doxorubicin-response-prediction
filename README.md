# Predicting Doxorubicin Sensitivity from Gene Expression (NCI-60)

Can a cancer cell line's baseline transcriptome predict how sensitive it is to
**doxorubicin**? Using real data from the NCI's **CellMiner** database, this
project finds that the answer depends almost entirely on how many genes you let
the model look at — and that at this sample size, one gene chosen from prior
biology beats genome-wide machine learning by a wide margin.

## Headline result

| Model | Features | Cross-validated R² | Permutation p |
|---|---|---|---|
| Genome-wide (nested CV, Ridge vs Random Forest) | 18,042 → 100 selected | **0.003** | 0.075 |
| ABCB1 alone | 1 | **0.170** | ≤ 0.005 |
| Known doxorubicin panel | 6 | 0.152 | ≤ 0.005 |
| Tissue of origin only | 8 | 0.019 | 0.035 |
| Tissue of origin + ABCB1 | 9 | 0.172 | ≤ 0.005 |

![Model comparison](notebooks/fig_model_comparison.png)

All models share the same 5-fold outer cross-validation split and the same
200-permutation null, so the numbers are directly comparable. With 200
permutations the smallest resolvable p-value is 1/201 ≈ 0.005; the three
targeted models hit that floor, meaning no permutation run exceeded the
observed R².

**The genome-wide model does not beat predicting the mean** (R² = 0.003,
p = 0.075). A single gene does (R² = 0.170). Adding five further
literature-supported genes made it slightly *worse* (0.152), which is what
overfitting looks like when n = 60.

![ABCB1 vs sensitivity](notebooks/fig_abcb1_scatter.png)

## Data

- **Source:** CellMiner / NCI Developmental Therapeutics Program, accessed
  programmatically through the `rcellminer` and `rcellminerData` Bioconductor
  packages — no manual downloads, so the export is reproducible.
- **Drug:** doxorubicin, **NSC 123127**. CellMiner lists several compounds
  matching "doxorubicin"; 123127 is the standard entry used throughout the
  CellMiner literature. NSC 759155 is also labelled "Doxorubicin", and the
  remainder (aldoxorubicin, morpholinodoxorubicin, deoxydoxorubicin and others)
  are analogues and are **not** interchangeable with it.
- **Response:** drug activity z-score across the panel. Higher = more sensitive.
  All 60 cell lines have a value; none dropped.
- **Expression:** CellMiner `exp` matrix — the 5-platform composite microarray
  z-scores, 25,040 genes. After removing genes with any missing value,
  **18,042 genes × 60 cell lines**.
- CellMiner also provides RNA-seq (`xsq`, log2 FPKM+1). Microarray was used here
  because it is the composite across five platforms and so less
  platform-dependent; repeating the analysis on `xsq` is a natural robustness
  check and is listed under extensions below.

## Method

n = 60 and p = 18,042. Every design decision follows from that.

1. **Unsupervised variance prefilter** to the top 5,000 genes. It never sees the
   response, so it is safe to run outside cross-validation.
2. **Nested cross-validation.** An inner 4-fold loop chooses the number of genes
   (F-test, k ∈ 10–100) and the model (ridge regression or random forest, with
   their hyperparameters); an outer 5-fold loop scores whatever the inner loop
   picked. Both feature selection and tuning happen *inside* the folds. Selecting
   genes on the full dataset and then cross-validating leaks the held-out fold
   into selection and inflates R² — the single most common error in this analysis.
3. **Permutation testing.** The response is shuffled 200 times and pushed through
   the identical procedure. At n = 60 a model with no real signal routinely posts
   a positive R² by chance, so a point estimate without a null distribution is
   not interpretable. The genome-wide null averaged R² = −0.156 with a 95th
   percentile of +0.018 — the observed 0.003 sits inside that noise.
4. **Targeted comparison** (`src/03_targeted_models.py`). Small models built from
   published doxorubicin biology, scored against the same folds and the same
   permutation procedure.

### On the choice of ABCB1

ABCB1 (P-glycoprotein) is the canonical doxorubicin efflux transporter and is
CellMiner's own flagship worked example for this drug; TOP2A is doxorubicin's
molecular target; SLFN11 is an established marker of DNA-damage sensitivity.
These genes were specified from the literature, not chosen by inspecting this
dataset's correlation table — which is what makes the comparison a hypothesis
test rather than circular reasoning. ABCB1 did also rank first in the
genome-wide fit, which is reassuring but is not the basis for selecting it.

## What the numbers mean

**The signal is real but univariate.** Marginal correlations with sensitivity:

| Gene | r | p | Direction |
|---|---|---|---|
| ABCB1 | −0.549 | 5.5 × 10⁻⁶ | efflux pump — higher expression, more resistance ✓ |
| TOP2A | +0.383 | 0.0025 | drug's target — higher expression, more sensitivity ✓ |
| SLFN11 | +0.292 | 0.024 | DNA-damage response marker ✓ |
| ABCC1 | −0.152 | 0.247 | not significant |
| ABCG2 | +0.099 | 0.453 | not significant |
| TP53 | +0.058 | 0.658 | not significant |

Three genes show significant associations in the mechanistically expected
directions. The problem is not that the data lack signal — it is that 60 samples
cannot support assembling thousands of candidate predictors into a stable
multivariate signature. Supporting evidence: the genome-wide model's top-ranked
features included several pseudogenes and uncharacterised loci (MRPS7P2,
KRT16P1, LOC400036, RPL23AP14), which is the signature of a model fitting noise.

**The result is not a tissue artefact.** Tissue of origin explains 25.3% of the
variance in doxorubicin sensitivity, so a gene signature that merely tracks
tissue identity would be easy to mistake for a drug-response signature. Testing
for this directly: tissue alone reaches R² = 0.019, while tissue + ABCB1 reaches
0.172 — essentially identical to ABCB1 alone (0.170). ABCB1 contributes ~0.15
beyond tissue; tissue contributes ~0.002 beyond ABCB1. The association is
carried by the gene, not by lineage.

**Takeaway:** under p ≫ n, prior biological knowledge outperformed feature
learning. The useful deliverable from a panel this size is a well-powered
univariate association, not a predictive model.

## Project history

**June 2026 — v1.** Pipeline built and verified end to end against synthetic demo
data with an injected signal, because the real CellMiner files had not been
wired in yet. The headline figure at that point (R² ≈ 0.29) came from that
synthetic data and has been removed; it described the simulation, not the drug.

**December 2026 — v2, this version.** Rebuilt against real CellMiner data and
re-examined from scratch. What changed:

- **Real data.** CellMiner is now pulled programmatically through `rcellminer`
  rather than by manual download, so the export is reproducible in one command.
- **Fixed a leakage bug.** v1 selected features on the full dataset and then
  cross-validated, which lets the held-out fold influence selection and inflates
  R². Selection and hyperparameter tuning now both run inside the folds (nested CV).
- **Added a null distribution.** v1 reported an R² with nothing to compare it
  against. At n = 60 a signal-free model routinely posts a positive R² by chance,
  so every result is now tested against 200 permutations.
- **Tested the model choice instead of assuming it.** v1 used a Random Forest.
  Ridge regression and Random Forest are now benchmarked against each other, and
  both against far simpler models.
- **Tested the obvious confounder.** Tissue of origin explains 25.3% of variance
  in sensitivity, so it is now modelled explicitly to check that the gene signal
  is not lineage in disguise.
- **The conclusion changed.** Under honest validation the genome-wide model does
  not generalise, while a single literature-chosen gene does. v1 would have
  reported a result that does not survive scrutiny.

The v1 numbers should not be cited. They are retained in git history only.

## Limitations

- n = 60 is small. R² estimates from 5-fold CV on 60 samples are themselves
  high-variance; treat 0.170 as evidence of a real association, not as a
  precise effect size.
- The permutation null for the genome-wide model covers the single configuration
  chosen by the inner loop, not the entire model search, so that p-value is
  mildly optimistic. It is non-significant regardless.
- Baseline (pre-treatment) expression only — this says nothing about
  transcriptional response to drug exposure.
- Cell lines are not patients: no tumour microenvironment, no immune system, no
  pharmacokinetics. ABCB1's association with in-vitro sensitivity does not imply
  it predicts clinical response.
- Associations are not causal. These genes are hypotheses.

## Running it

```bash
# 1. Export real CellMiner data (R; once, ~382 MB package download)
#    In R: options(timeout = 3600)
#          BiocManager::install(c("rcellminer", "rcellminerData"))
#          setwd("<repo root>"); source("src/01_export_cellminer.R", echo = TRUE)

# 2. Python environment
pip install -r requirements.txt

# 3. Genome-wide nested CV + permutation null
python src/02_model.py 200

# 4. Targeted model comparison
python src/03_targeted_models.py 200

# 5. Regenerate figures
python src/04_figures.py
```

Both Python scripts read from `data/` relative to the working directory, so run
them from the repo root. The exported CSVs are gitignored — they regenerate in
seconds from step 1.

## Repo structure

```
src/01_export_cellminer.R      CellMiner -> CSV export (expression, activity, tissue)
src/02_model.py                genome-wide nested CV + permutation null
src/03_targeted_models.py      ABCB1 / known-panel / tissue comparison
src/04_figures.py              regenerates all figures from real results
data/                          exported CSVs (gitignored, regenerable)
results_cv_predictions.csv     observed vs cross-validated predictions
results_gene_scores.csv        genome-wide gene ranking (descriptive only)
results_permutation_null.txt   null R2 distribution
results_targeted_models.csv    targeted model comparison table
notebooks/fig_*.png            figures, regenerated by src/04_figures.py
```

## Possible extensions

- Repeat on CellMiner's RNA-seq matrix (`xsq`) to confirm the ABCB1 result is not
  a microarray platform artefact.
- Run the same procedure across many NCI-60 drugs: which have a single dominant
  predictor like ABCB1, and which are genuinely polygenic?
- Validate the ABCB1 association in a larger panel (GDSC, ~900 cell lines) where
  n is sufficient for multivariate modelling, and test whether genome-wide
  methods overtake single-gene models as n grows.
- Reframe as sensitive/resistant classification and compare ROC-AUC, which can be
  more stable than R² at small n.
