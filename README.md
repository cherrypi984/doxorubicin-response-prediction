# Predicting Doxorubicin Sensitivity from Gene Expression (NCI-60)

Can a cancer cell line's baseline transcriptome predict how sensitive it is to
doxorubicin? Using real data from the NCI's CellMiner database, this project
finds that the largest and most statistically significant effect in the analysis
is an artefact, while a much smaller one holds up.

The useful finding is methodological. Cross-validation and a permutation null
were not enough to tell those two apart. Both cleared p ≤ 0.005. Influence and
rank-based diagnostics were what separated them.

## Results

| Model | Features | CV R² | Permutation p |
|---|---|---|---|
| Genome-wide (nested CV, Ridge vs Random Forest) | 18,042 → 100 selected | 0.003 | 0.075 |
| ABCB1 alone | 1 | 0.170 | ≤ 0.005 |
| Known doxorubicin panel | 6 | 0.152 | ≤ 0.005 |
| Tissue of origin only | 8 | 0.019 | 0.035 |
| Tissue of origin + ABCB1 | 9 | 0.172 | ≤ 0.005 |

![Model comparison](notebooks/fig_model_comparison.png)

Genome-wide modelling fails outright. Its R² of 0.003 sits inside its own
permutation null, which had a mean of -0.156 and a 95th percentile of +0.018.

![Permutation null](notebooks/fig_permutation_null.png)

Read at face value, the table says one literature-chosen gene beats genome-wide
machine learning. That reading does not survive the next section.

## Checking which associations hold

Each candidate gene went through the same checks: rank correlation,
leave-one-out influence, outlier exclusion, rank-transformed CV, and CV-seed
stability.

| Gene | Skew | Pearson | Spearman | CV R² | Rank CV R² | Drop NCI/ADR-RES | r among 53 ordinary lines |
|---|---|---|---|---|---|---|---|
| ABCB1 | +2.76 | -0.549 | -0.084 | 0.170 | -0.066 | 0.067 | +0.108 (p = 0.44) |
| TOP2A | -0.37 | +0.383 | +0.287 | 0.021 | 0.034 | 0.004 | +0.328 |
| SLFN11 | +0.33 | +0.292 | +0.373 | 0.055 | +0.113 | 0.113 | +0.465 (p = 0.0005) |

How to read it:

- A rank CV R² above the raw CV R² means the association is monotone across the
  panel rather than produced by a few extreme values. SLFN11 rises; ABCB1 goes
  negative.
- Dropping NCI/ADR-RES should not matter much. ABCB1 loses 60% of its R².
  SLFN11 gains.
- Restricting to ordinary lines should not flip a sign. ABCB1 flips from -0.549
  to +0.108 and loses significance. SLFN11 strengthens to +0.465.

![ABCB1 vs SLFN11](notebooks/fig_abcb1_vs_slfn11.png)

### Why ABCB1 fails

ABCB1 expression is strongly right-skewed. Fifty-three of the 60 lines sit near
the floor and seven are high expressers. The most influential single line is
OV:NCI/ADR-RES, at ABCB1 z = 4.11 and sensitivity z = -4.45. Dropping that one
line moves r from -0.549 to -0.301.

NCI/ADR-RES is an adriamycin-resistant line derived from OVCAR-8 that
overexpresses MDR1 / P-glycoprotein, and it was added to the NCI-60 because it
is a multidrug-resistance model. It is also an ICLAC-registered misidentified
line. It was labelled MCF-7/ADR for years and assumed to be a breast line until
DNA fingerprinting showed otherwise.

- Liscovitch & Ravid (2007), *Cancer Lett* 245:350–2. [PMID 16504380](https://pubmed.ncbi.nlm.nih.gov/16504380/)
- [NCI DTP statement on NCI/ADR-RES](https://dtp.cancer.gov/discovery_development/nci-60/nci-adrres.htm)
- [Cellosaurus CVCL_1452](https://www.cellosaurus.org/CVCL_1452)

Testing whether ABCB1 expression predicts doxorubicin resistance using a line
that was selected for ABCB1-mediated doxorubicin resistance is circular.

The other six high expressers are not engineered, but they are not neutral
either. Three of the eight renal lines fall in that group, and renal carcinoma
constitutively overexpresses P-glycoprotein. The high-ABCB1 tail is one
engineered line plus a lineage effect, which is why the association does not
generalise.

| Line | ABCB1 z | Tissue |
|---|---|---|
| OV:NCI/ADR-RES | +4.11 | ovarian (engineered MDR model) |
| CO:HCT-15 | +3.12 | colon |
| RE:CAKI-1 | +2.35 | renal |
| RE:UO-31 | +2.09 | renal |
| ME:SK-MEL-5 | +1.58 | melanoma |
| LC:EKVX | +1.33 | lung |
| RE:A498 | +1.18 | renal |

### Why SLFN11 holds

SLFN11 passes every check, and its effect strengthens under each one. It also
reproduces an established result. Zoppoli et al. used this same NCI-60 panel to
show that SLFN11 expression correlates with response to topoisomerase I and II
inhibitors, alkylating agents and DNA synthesis inhibitors. Doxorubicin is a
topoisomerase II inhibitor, so it falls in that class.

- Zoppoli et al. (2012), *PNAS* 109:15030–5. [PMID 22927417](https://pubmed.ncbi.nlm.nih.gov/22927417/)
- Shee et al. (2019), *PLoS ONE* 14:e0224267. SLFN11 was the only transcript
  correlated with DNA-damaging-agent sensitivity across three independent
  cell-line datasets.

SLFN11 was not picked by scanning the correlation table. It was in the a priori
panel as a DNA-damage response marker before any of these checks ran.

## Conclusion

Genome-wide modelling does not work at this sample size. R² = 0.003 sits inside
its own null, and the top-ranked features included pseudogenes and
uncharacterised loci (MRPS7P2, KRT16P1, LOC400036, RPL23AP14), which is what a
model fitting noise looks like.

The largest apparent effect, ABCB1, is an artefact of one engineered cell line
plus a renal lineage effect. It would have been reported as the project's main
finding on the strength of CV R² = 0.170 at p ≤ 0.005.

SLFN11 is a real association (ρ = +0.373, p = 0.003; r = +0.465, p = 0.0005
among ordinary lines). It is modest in size and consistent with published
NCI-60 biology.

Effect size and p-value ranked these two backwards. ABCB1 had the larger effect
and the smaller p-value and was wrong. The checks that sorted them out cost a
few lines of code.

## Data

- Source: CellMiner / NCI Developmental Therapeutics Program, via the
  `rcellminer` and `rcellminerData` Bioconductor packages. No manual downloads.
- Drug: doxorubicin, NSC 123127. CellMiner lists several matching compounds and
  123127 is the standard entry. NSC 759155 is also labelled "Doxorubicin", and
  the rest (aldoxorubicin, morpholinodoxorubicin, deoxydoxorubicin) are
  analogues, not substitutes.
- Response: activity z-score, where higher means more sensitive. All 60 lines
  have a value.
- Expression: CellMiner `exp`, the five-platform composite microarray z-scores.
  25,040 genes, reduced to 18,042 × 60 after dropping genes with missing values.
- CellMiner also ships RNA-seq (`xsq`). Repeating the analysis on it is listed
  under extensions.

## Method

n = 60 and p = 18,042. Every decision follows from that.

1. Unsupervised variance prefilter to 5,000 genes. It never sees the response,
   so it is safe to run outside cross-validation.
2. Nested cross-validation. An inner 4-fold loop picks the gene count (F-test,
   k between 10 and 100) and the model (ridge or random forest). An outer 5-fold
   loop scores whatever the inner loop picked. Selecting genes on the full
   dataset and then cross-validating leaks the held-out fold into selection and
   inflates R².
3. Permutation testing, 200 shuffles of the response through the same procedure.
4. Targeted models drawn from published doxorubicin biology: ABCB1 as the efflux
   transporter, TOP2A as the molecular target, SLFN11 as a DNA-damage marker.
   All three were specified in advance.
5. The checks described above, which reversed the conclusion.

CV R² for the ABCB1 model across 20 CV seeds has a mean of 0.160 and a standard
deviation of 0.038. A single R² from one split is not a stable quantity at
n = 60.

## Project history

June 2026, v1. Built against synthetic demo data with an injected signal. The
headline then (R² ≈ 0.29) described the simulation rather than the drug, and has
been removed.

December 2026, v2. Rebuilt on real CellMiner data:

- Real data via `rcellminer`, reproducible in one command.
- Fixed a leakage bug. v1 selected features outside the CV folds.
- Added a permutation null. v1 reported an R² with nothing to compare it to.
- Benchmarked the model choice instead of assuming Random Forest.
- Tested tissue of origin as a confounder.
- Added influence and rank-based checks, which overturned the headline. The
  single-gene result that cleared the permutation null at p ≤ 0.005 turned out
  to be an artefact of one engineered cell line. Without that step the project
  would have reported a false positive with a respectable p-value attached.

v1 numbers should not be cited. They remain in git history only.

## Limitations

- n = 60 is small. CV R² has a standard deviation of about 0.04 across splits.
- The genome-wide permutation null covers the configuration chosen by the inner
  loop rather than the whole model search, so that p-value is mildly optimistic.
  It is non-significant either way.
- Baseline expression only. Nothing here speaks to transcriptional response
  after drug exposure.
- Cell lines are not patients. No microenvironment, no immune system, no
  pharmacokinetics.
- The NCI-60 contains deliberately drug-selected derivatives. Any drug-response
  analysis on this panel should check whether they are driving the result.
- SLFN11's effect is real but small, at a rank CV R² of about 0.11. It is an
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
python src/05_robustness.py          # rank, influence and stability checks
python src/04_figures.py             # regenerate figures
```

Run these from the repo root. The exported CSVs are gitignored and regenerate in
seconds.

## Repo structure

```
src/01_export_cellminer.R      CellMiner to CSV (expression, activity, tissue)
src/02_model.py                genome-wide nested CV + permutation null
src/03_targeted_models.py      ABCB1 / known-panel / tissue comparison
src/05_robustness.py           rank, influence, exclusion, stability checks
src/04_figures.py              regenerates all figures
data/                          exported CSVs (gitignored, regenerable)
results_*.csv / .txt           predictions, gene scores, nulls, check results
notebooks/fig_*.png            figures
```

## Possible extensions

- Exclude drug-selected derivatives from the panel up front and rerun everything.
- Repeat on CellMiner's RNA-seq matrix (`xsq`) to rule out a platform artefact.
- Test SLFN11 against other topoisomerase II inhibitors in the panel. If the
  association is mechanistic it should generalise across the drug class.
- Move to GDSC, with roughly 900 lines, where n may support multivariate
  modelling, and ask whether genome-wide methods overtake single-gene models as
  n grows.
- Sweep many NCI-60 drugs and count how often an apparent single-gene predictor
  traces back to a handful of high-leverage lines.
