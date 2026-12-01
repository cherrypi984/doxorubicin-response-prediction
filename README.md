# Predicting Doxorubicin Sensitivity from Gene Expression (NCI-60)

A pipeline to predict cancer cell line sensitivity to **Doxorubicin** (a widely used chemotherapy drug) from baseline gene expression, built for the public **CellMiner** database (National Cancer Institute / NIH, [discover.nci.nih.gov/cellminer](https://discover.nci.nih.gov/cellminer/)). It is currently tested on simulated demo data; running it on the real CellMiner files is the next step.

## Why

Drug efficacy varies a lot across tumours, even for the same drug at the same dose. This project asks: can a cell line's baseline transcriptome predict its sensitivity to doxorubicin, and does the model land on biologically sensible genes (drug-efflux transporters, the drug's molecular target) rather than noise? CellMiner's own developers use exactly this question — doxorubicin resistance via the ABCB1 efflux transporter — as their flagship example, making it a well-grounded place to start.

## Result (on demo data — see note below)

- **Test R² ≈ 0.29**, 5-fold CV R² ≈ 0.15 (Random Forest, top 80 most variable genes as features; NCI-60 has only 60 cell lines total, so both the feature count and model depth are kept modest to avoid overfitting)
- Both metrics are on demo data — swap file paths per DATA_SOURCES.md for real CellMiner results.
- Top predictive genes: **ABCB1** (by a wide margin — the classic doxorubicin efflux/multidrug-resistance gene), **TOP2A** (doxorubicin's molecular target), **ABCC1** (another efflux transporter), with TP53 and NFE2L2 further down the list. These are the genes built into the simulated data as drivers, so recovering them shows the pipeline works, not that the biology is confirmed.

![Feature importance](notebooks/fig_feature_importance.png)

## Pipeline

1. Load CellMiner drug-activity z-scores, pull out the Doxorubicin row (NSC 123127)
2. Load CellMiner gene expression z-scores (5-platform composite), reshape to cell-lines × genes
3. Merge by cell line — both files share the same `TISSUE:CellLine` naming, so no separate ID system to translate
4. Feature selection: top N most variable genes
5. Train/evaluate a regularised Random Forest regressor (drug activity z-score prediction)
6. Inspect feature importances for biological plausibility

## Repo structure

```
data/                 CellMiner files go here (see DATA_SOURCES.md)
notebooks/            main analysis notebook
src/generate_demo_data.py   builds synthetic demo files with a known signal
requirements.txt
```

## Running it

```bash
pip install -r requirements.txt
python src/generate_demo_data.py     # builds small synthetic demo data
jupyter notebook notebooks/doxorubicin_response_prediction.ipynb
```

**Important:** the notebook ships pointed at small synthetic demo files (`data/*_demo.txt`) with an injected signal, so the full pipeline can be verified end-to-end immediately. The R²/feature results above are therefore from the demo data, not real CellMiner data. To get real results, download the two real CellMiner files (instructions in `data/DATA_SOURCES.md`) and swap the file paths in the second notebook cell — the rest of the pipeline runs unchanged.

## Limitations

- Baseline (pre-treatment) expression only — doesn't capture transcriptional response to drug exposure
- Only 60 cell lines total — much smaller than larger pharmacogenomic screens, so estimates here are noisier than they would be with a bigger panel
- Cell lines lack a tumour microenvironment, an immune system, and pharmacokinetics
- Feature importance reflects predictive power, not proven causality — flagged genes are hypotheses, not conclusions

## Possible extensions

- Repeat across multiple NCI-60 drugs to see which predictive genes are doxorubicin-specific vs. general chemoresistance markers
- Reframe as classification (sensitive/resistant) and compare ROC-AUC, which may be more robust given the small sample size
- Incorporate mutation/copy-number data from CellMiner's other datasets alongside expression
