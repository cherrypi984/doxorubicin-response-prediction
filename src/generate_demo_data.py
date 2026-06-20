"""
generate_demo_data.py
----------------------
Creates small synthetic files that mimic the structure of the real GDSC
drug-response file and the GDSC1000 gene-expression file, so the analysis
notebook can be run end-to-end immediately (for development/testing).

THIS IS NOT REAL DATA. It exists only so you can verify the pipeline works
before swapping in the real GDSC files (see data/DATA_SOURCES.md).

Run:
    python src/generate_demo_data.py
"""

import numpy as np
import pandas as pd

rng = np.random.default_rng(42)

N_CELL_LINES = 300
N_GENES = 1500
N_DRIVER_GENES = 15  # genes that actually drive doxorubicin sensitivity in this synthetic world

cosmic_ids = [905000 + i for i in range(N_CELL_LINES)]
cell_line_names = [f"CL_{i:04d}" for i in range(N_CELL_LINES)]
gene_symbols = [f"GENE{i:05d}" for i in range(N_GENES)]

# known doxorubicin resistance-associated genes get realistic-sounding names
# (efflux transporters ABCB1/ABCC1/ABCG2 and stress-response NFE2L2 raise IC50
# i.e. more resistance; the drug's target TOP2A and functional TP53 lower it)
known_resistance_genes = ["ABCB1", "ABCC1", "ABCG2", "TOP2A", "TP53", "NFE2L2"]
known_gene_weights = [1.6, 1.3, 1.1, -1.4, -0.9, 1.0]
for i, g in enumerate(known_resistance_genes):
    gene_symbols[i] = g

# ---------------------------------------------------------------------------
# 1. Gene expression matrix (genes x cell lines), GDSC1000-style wide format
# ---------------------------------------------------------------------------
expr = rng.normal(loc=6, scale=1.2, size=(N_GENES, N_CELL_LINES))
driver_idx = np.arange(N_DRIVER_GENES)
# driver genes get higher variance so they survive variance-based feature selection,
# same as real biology where causally relevant genes tend to be differentially expressed
expr[driver_idx, :] = rng.normal(loc=6, scale=2.5, size=(N_DRIVER_GENES, N_CELL_LINES))

expr_df = pd.DataFrame(
    expr,
    index=gene_symbols,
    columns=[f"DATA.{cid}" for cid in cosmic_ids],
)
expr_df.insert(0, "GENE_title", [f"{g} description" for g in gene_symbols])
expr_df.insert(0, "GENE_SYMBOLS", gene_symbols)
expr_df.to_csv("data/Cell_line_RMA_proc_basalExp_demo.txt", sep="\t", index=False)

# ---------------------------------------------------------------------------
# 2. Drug response file, GDSC2-dataset.csv-style long format (multiple drugs,
#    we only really need DOXORUBICIN rows but include a couple of decoys)
# ---------------------------------------------------------------------------
driver_expr = expr[driver_idx, :]  # shape: N_DRIVER_GENES x N_CELL_LINES
weights = rng.normal(0, 0.4, size=N_DRIVER_GENES)
weights[: len(known_gene_weights)] = known_gene_weights
signal = weights @ driver_expr  # linear combination -> ties IC50 to expression
noise = rng.normal(0, 0.6, size=N_CELL_LINES)
ln_ic50_dox = 2.0 + 0.5 * signal + noise

rows = []
for cid, cname, ic50 in zip(cosmic_ids, cell_line_names, ln_ic50_dox):
    rows.append({
        "COSMIC_ID": cid,
        "Cell line name": cname,
        "Drug name": "Doxorubicin",
        "Drug Id": 133,
        "LN_IC50": ic50,
        "AUC": 1 / (1 + np.exp(ic50 / 3)),
    })
    # a decoy drug with unrelated random response, just to mimic the real
    # file containing many drugs that you have to filter out
    rows.append({
        "COSMIC_ID": cid,
        "Cell line name": cname,
        "Drug name": "Cisplatin",
        "Drug Id": 1005,
        "LN_IC50": rng.normal(1.5, 1.2),
        "AUC": rng.uniform(0.3, 0.9),
    })

resp_df = pd.DataFrame(rows)
resp_df.to_csv("data/GDSC2-dataset_demo.csv", index=False)

print("Demo files written to data/:")
print(" - Cell_line_RMA_proc_basalExp_demo.txt", expr_df.shape)
print(" - GDSC2-dataset_demo.csv", resp_df.shape)
print("\nTrue driver genes used to simulate the doxorubicin signal:", known_resistance_genes)
