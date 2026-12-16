# Export NCI-60 expression + doxorubicin activity from CellMiner to CSV.
# Run from the REPO ROOT: source("src/01_export_cellminer.R", echo = TRUE)
#
# BiocManager::install(c("rcellminer", "rcellminerData"))
# (rcellminerData is ~382 MB; set options(timeout = 3600) first)

library(rcellminer)
library(rcellminerData)

dir.create("data", showWarnings = FALSE)

# ---- 1. Drug ----
# searchForNscs returns several doxorubicin entries. 123127 is the standard
# compound used throughout the CellMiner literature. Note that 759155 is also
# labelled "Doxorubicin"; the rest are analogues (aldoxorubicin, morpholino-
# doxorubicin, etc.) and are NOT interchangeable with it.
print(searchForNscs("doxorubicin"))
NSC <- "123127"

drugAct <- exprs(getAct(rcellminerData::drugData))
cat("drugAct dims:", dim(drugAct), "\n")
stopifnot(NSC %in% rownames(drugAct))

act <- drugAct[NSC, , drop = FALSE]
cat("non-missing cell lines:", sum(!is.na(act)), "of", ncol(act), "\n")
cat("activity range:", range(act, na.rm = TRUE), "\n")
# Values centred near 0 => z-scored activity. Higher = more sensitive either way.
write.csv(t(act), "data/activity_doxorubicin.csv")

# ---- 2. Expression ----
molData <- getMolDataMatrices()
print(names(molData))
# "exp" = microarray (5-platform composite z-scores). "xsq" = RNA-seq
# log2(FPKM+1). Using "exp"; see README for why, and for the xsq robustness check.
PLATFORM <- "exp"

expr <- molData[[PLATFORM]]
rownames(expr) <- sub(paste0("^", PLATFORM), "", rownames(expr))
cat("expr dims:", dim(expr), "\n")
write.csv(expr, "data/expression_nci60.csv")

# ---- 3. Tissue of origin, for the confounding check ----
cs <- loadNciColorSet(returnDf = TRUE)
rownames(cs) <- cs$abbrCellLines   # must match expression column names
write.csv(cs, "data/cellline_annot.csv")
print(utils::head(cs))

# ---- 4. Sanity check: do the files line up? ----
e <- read.csv("data/expression_nci60.csv", row.names = 1, check.names = FALSE)
a <- read.csv("data/activity_doxorubicin.csv", row.names = 1, check.names = FALSE)
cat("\nshared cell lines:", length(intersect(colnames(e), rownames(a))), "\n")
cat("Done. Files in data/.\n")
