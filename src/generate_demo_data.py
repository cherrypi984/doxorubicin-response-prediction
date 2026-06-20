"""
generate_demo_data.py
----------------------
Creates small synthetic files that mimic the structure of the real NCI-60
CellMiner files (gene transcript z-scores + DTP drug activity z-scores), so
the analysis notebook can be run end-to-end immediately (for development/
testing) before the real files are downloaded.

THIS IS NOT REAL DATA. It exists only so you can verify the pipeline works
before swapping in the real CellMiner files (see data/DATA_SOURCES.md).

Run:
    python src/generate_demo_data.py
"""

import numpy as np
import pandas as pd

rng = np.random.default_rng(42)

# The real NCI-60 panel: 60 cell lines, named "TISSUE:CellLine"
TISSUE_COUNTS = {
    "BR": 5, "CNS": 6, "CO": 7, "LE": 6, "ME": 9,
    "LU": 9, "OV": 7, "PR": 2, "RE": 8, "MISC": 1,
}
cell_lines = []
for tissue, n in TISSUE_COUNTS.items():
    for i in range(n):
        cell_lines.append(f"{tissue}:LINE_{i:02d}")
cell_lines = cell_lines[:60]

N_GENES = 1500
N_DRIVER_GENES = 15

gene_symbols = [f"GENE{i:05d}" for i in range(N_GENES)]

# known doxorubicin resistance-associated genes get realistic-sounding names
# (efflux transporters ABCB1/ABCC1/ABCG2 and stress-response NFE2L2 raise
# resistance i.e. higher z-score "activity" is interpreted as more resistant
# in this simplified demo; the drug's target TOP2A and functional TP53 push
# the other way)
known_resistance_genes = ["ABCB1", "ABCC1", "ABCG2", "TOP2A", "TP53", "NFE2L2"]
known_gene_weights = [1.6, 1.3, 1.1, -1.4, -0.9, 1.0]
for i, g in enumerate(known_resistance_genes):
    gene_symbols[i] = g

# ---------------------------------------------------------------------------
# 1. Gene transcript z-score matrix (genes x cell lines), CellMiner-style
# ---------------------------------------------------------------------------
expr = rng.normal(loc=0, scale=1.0, size=(N_GENES, len(cell_lines)))
driver_idx = np.arange(N_DRIVER_GENES)
# driver genes get higher variance so they survive variance-based feature
# selection, same as real biology where causally relevant genes tend to vary
expr[driver_idx, :] = rng.normal(loc=0, scale=2.2, size=(N_DRIVER_GENES, len(cell_lines)))

expr_df = pd.DataFrame(expr, index=gene_symbols, columns=cell_lines)
expr_df.insert(0, "Gene name", gene_symbols)  # CellMiner exports label the gene identifier column like this
expr_df.to_csv("data/nci60_RNA_5platform_zscore_demo.txt", sep="\t", index=False)

# ---------------------------------------------------------------------------
# 2. Drug activity z-score file, DTP NCI-60 style (rows = drugs/NSCs,
#    columns = same 60 cell lines). We only really need Doxorubicin
#    (NSC 123127) but include a couple of decoy drugs too.
# ---------------------------------------------------------------------------
driver_expr = expr[driver_idx, :]
weights = rng.normal(0, 0.3, size=N_DRIVER_GENES)
weights[: len(known_gene_weights)] = known_gene_weights
signal = weights @ driver_expr
noise = rng.normal(0, 0.4, size=len(cell_lines))
dox_zscore = 0.7 * signal + noise  # higher = more resistant, in this demo's convention

drug_rows = []
drug_rows.append({"NSC": 123127, "Drug name": "Doxorubicin", **dict(zip(cell_lines, dox_zscore))})
# decoy drug with unrelated random response, to mimic the real file containing many drugs
decoy_zscore = rng.normal(0, 1.0, size=len(cell_lines))
drug_rows.append({"NSC": 119875, "Drug name": "Cisplatin", **dict(zip(cell_lines, decoy_zscore))})

drug_df = pd.DataFrame(drug_rows)
drug_df.to_csv("data/DTP_NCI60_ZSCORE_demo.txt", sep="\t", index=False)

print("Demo files written to data/:")
print(" - nci60_RNA_5platform_zscore_demo.txt", expr_df.shape)
print(" - DTP_NCI60_ZSCORE_demo.txt", drug_df.shape)
print("\nTrue driver genes used to simulate the doxorubicin signal:", known_resistance_genes)
print(f"NCI-60 demo panel has {len(cell_lines)} cell lines across {len(TISSUE_COUNTS)} tissue types")
