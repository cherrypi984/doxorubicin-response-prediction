# Predicting Doxorubicin Sensitivity from Gene Expression

Predicting cancer cell line sensitivity to **doxorubicin** (a widely used chemotherapy drug) from baseline gene expression, using the public [GDSC](https://www.cancerrxgene.org/) (Genomics of Drug Sensitivity in Cancer) dataset, and checking whether the model recovers genes already known to drive doxorubicin resistance.

## Why

Drug efficacy varies a lot across tumors, even for the same drug at the same dose. This project asks: can a cell line's baseline transcriptome predict how sensitive it is to doxorubicin, and does the model land on biologically sensible genes (drug-efflux transporters, the drug's molecular target) rather than noise?

## Result (on demo data — see note below)

- **Test R² ≈ 0.54**, 5-fold CV R² ≈ 0.49 (Random Forest, top 500 most variable genes as features)
- Top predictive genes: **TOP2A** (doxorubicin's molecular target), **ABCB1 / ABCG2 / ABCC1** (drug-efflux transporters — the classic multidrug-resistance genes), **TP53**, **NFE2L2**

![Feature importance](notebooks/fig_feature_importance.png)

## Pipeline

1. Load GDSC drug-response data, filter to doxorubicin
2. Load GDSC1000 baseline gene expression, reshape to cell-lines × genes
3. Merge by cell line (COSMIC ID)
4. Feature selection: top N most variable genes
5. Train/evaluate a Random Forest regressor (LN_IC50 prediction)
6. Inspect feature importances for biological plausibility

## Repo structure

```
data/                 GDSC files go here (see DATA_SOURCES.md)
notebooks/            main analysis notebook
src/generate_demo_data.py   builds synthetic demo files with a known signal
src/pipeline_test.py        plain-script version of the pipeline, for quick local runs
requirements.txt
```

## Running it

```bash
pip install -r requirements.txt
python src/generate_demo_data.py     # builds small synthetic demo data
jupyter notebook notebooks/doxorubicin_response_prediction.ipynb
```

**Important:** the notebook ships pointed at small synthetic demo files (`data/*_demo.*`) with an injected signal, so the full pipeline can be verified end-to-end immediately. The R²/feature results above are therefore from the demo data, not real GDSC data. To get real results, download the two real GDSC files (instructions in `data/DATA_SOURCES.md`) and swap the file paths in the second notebook cell — the rest of the pipeline runs unchanged.

## Limitations

- Baseline (pre-treatment) expression only — doesn't capture transcriptional response to drug exposure
- Cell lines lack tumor microenvironment, immune system, and pharmacokinetics
- Feature importance reflects predictive power, not proven causality — flagged genes are hypotheses, not conclusions

## Possible extensions

- Repeat across multiple GDSC drugs to see which predictive genes are doxorubicin-specific vs. general chemoresistance markers
- Reframe as classification (sensitive/resistant) and compare ROC-AUC
- Incorporate mutation/copy-number data alongside expression
