# Data sources

This project uses two files from the **Genomics of Drug Sensitivity in Cancer (GDSC)** project (Wellcome Sanger Institute), which screened hundreds of drugs across ~1,000 cancer cell lines.

## 1. Drug response data

- Go to: https://www.cancerrxgene.org/downloads/bulk_download
- Under "Drug Screening - IC50s", download **GDSC2-dataset.csv** (or GDSC1 if you prefer the older/larger screen — GDSC2 is the more recent, higher-quality assay and is what the notebook is set up for; if duplicate IC50s exist for a cell line/drug pair across GDSC1 and GDSC2, the GDSC project recommends keeping the GDSC2 value).
- Save it as `data/GDSC2-dataset.csv`

This file is in long format: one row per (cell line, drug) pair, with columns including drug name, COSMIC cell line ID, and `LN_IC50`.

## 2. Gene expression data

- Go to: https://www.cancerrxgene.org/gdsc1000/GDSC1000_WebResources/Home.html
- Find **"RMA normalised expression data for cell-lines"**, download it, unzip if needed
- Save it as `data/Cell_line_RMA_proc_basalExp.txt`

This file is in wide format: one row per gene, one column per cell line (column names prefixed `DATA.<COSMIC_ID>`).

## 3. (Optional) Cell line annotations

- On the same bulk download page: `Cell_Lines_Details.xlsx` — useful if you want to add tissue type / cancer type as a feature or for stratifying results, not required for the base pipeline.

## Once downloaded

Open `notebooks/doxorubicin_response_prediction.ipynb` and update the two filenames:

```python
RESPONSE_FILE = "../data/GDSC2-dataset.csv"
EXPRESSION_FILE = "../data/Cell_line_RMA_proc_basalExp.txt"
```

then run all cells. Note GDSC occasionally tweaks column names between releases — the notebook's `find_col()` helper matches by substring (e.g. anything containing "cosmic") rather than an exact name, but if loading fails, print `resp.columns` / `expr.columns` and adjust the candidate substrings in `find_col` calls.

## Demo data

`src/generate_demo_data.py` generates small synthetic files (`*_demo.csv` / `*_demo.txt`) with the same structure as the real files, with a known signal injected (a handful of genes, including realistic names like `ABCB1` and `TOP2A`, are made to actually drive the simulated IC50 values). This lets you verify the whole pipeline runs correctly before downloading ~hundreds of MB of real data. The notebook is pre-configured to use the demo files by default — swap the paths above once you have the real ones.
