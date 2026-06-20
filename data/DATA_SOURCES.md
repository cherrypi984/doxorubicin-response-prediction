# Data sources

This project uses two files from **CellMiner** (National Cancer Institute / National Institutes of Health), which has screened the **NCI-60** panel of 60 diverse human cancer cell lines against tens of thousands of compounds since 1990.

Official site: https://discover.nci.nih.gov/cellminer/
Download page: https://discover.nci.nih.gov/cellminer/loadDownload.do

## 1. Drug activity z-scores

Direct download: https://discover.nci.nih.gov/cellminer/download/processeddataset/DTP_NCI60_ZSCORE.zip

- Unzip it, find the data file inside (an Excel/CSV file with one row per compound, identified by **NSC number**, and one column per NCI-60 cell line).
- Doxorubicin's NSC number is **123127** — you can also look it up by name if the NSC lookup doesn't match exactly.
- Save / rename the underlying data file as `data/DTP_NCI60_ZSCORE.txt` (convert from Excel to a tab- or comma-separated file if needed — `pandas.read_excel()` also works if you'd rather keep it as `.xlsx`, just adjust the `pd.read_csv` call in the notebook to `pd.read_excel`).

## 2. Gene expression z-scores

Direct download: https://discover.nci.nih.gov/cellminer/download/processeddataset/nci60_RNA__5_Platform_Gene_Transcript_Average_z_scores.zip

- This is a composite z-score across 5 microarray platforms — generally the most robust single expression dataset CellMiner offers, and the one used in CellMiner's own publications for the ABCB1/doxorubicin example this project is modeled on.
- Save / rename the underlying file as `data/nci60_RNA_5platform_zscore.txt`.
- If you'd rather use straight RNA-seq instead, swap in **RNA: RNA-seq - composite expression** from the [download page](https://discover.nci.nih.gov/cellminer/loadDownload.do) instead — the loading code should still work as long as the file has a gene-identifier column plus one column per cell line.

## A note on file structure

CellMiner's raw exports sometimes have a few extra header/description rows above the actual data table (common for older bioinformatics resources). **Open the file in Excel first** and check where the real header row (with column names like cell line IDs) actually starts. If it's not row 1, add a `skiprows=N` argument to the `pd.read_csv(...)` calls in the notebook, where N is the number of rows to skip.

Both files use the same cell line naming convention (`TISSUE:CellLine`, e.g. `BR:MCF7`, `LE:CCRF_CEM`), so once both are loaded, no separate ID-translation step is needed — they merge directly on cell line name.

## Once downloaded

Open `notebooks/doxorubicin_response_prediction.ipynb` and update the two filenames in the second code cell:

```python
DRUG_FILE = "../data/DTP_NCI60_ZSCORE.txt"
EXPRESSION_FILE = "../data/nci60_RNA_5platform_zscore.txt"
```

then run all cells. If a column isn't found, the notebook will raise a clear error naming which candidate substrings it looked for — print `drug.columns` / `expr.columns` and adjust the `find_col(...)` candidate lists if CellMiner's exact header names differ from what's expected.

## Demo data

`src/generate_demo_data.py` generates small synthetic files (`*_demo.txt`) with the same structure as the real files (60 cell lines, `TISSUE:CellLine` naming, a Doxorubicin row at NSC 123127), with a known signal injected — a handful of genes, including realistic names like `ABCB1` and `TOP2A`, are made to actually drive the simulated activity z-scores. This lets you verify the whole pipeline runs correctly before downloading the real files. The notebook is pre-configured to use the demo files by default — swap the paths above once you have the real ones.
