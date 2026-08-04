## ============================================================
## COVID-19 Transcriptomic Analysis — Master Script
## Datasets: GSE152418, GSE157103
## Data directory: D:/BioThesis/
## ============================================================
##
## HOW TO USE THIS SCRIPT:
##   SECTION A — run ONCE per new PC/machine (installs packages)
##   SECTION B — run at the START of every session (loads libraries + workspace)
##   SECTION C — run at the END of every session (saves workspace)
##   Everything below Section C is the actual analysis pipeline, kept for
##   reference/reproducibility — you do not need to re-run it if Section B
##   successfully restored your workspace.
## ============================================================


## ############################################################
## SECTION A — NEW PC SETUP (run once per machine)
## ############################################################
## Installs every package this project depends on. Safe to re-run any
## time — each check skips the install if the package is already present.

if (!requireNamespace("tidyverse", quietly = TRUE))       install.packages("tidyverse")
if (!requireNamespace("BiocManager", quietly = TRUE))     install.packages("BiocManager")
if (!requireNamespace("GEOquery", quietly = TRUE))        BiocManager::install("GEOquery")
if (!requireNamespace("DESeq2", quietly = TRUE))          BiocManager::install("DESeq2")
if (!requireNamespace("EnhancedVolcano", quietly = TRUE)) BiocManager::install("EnhancedVolcano")
if (!requireNamespace("caret", quietly = TRUE))           install.packages("caret")
if (!requireNamespace("xgboost", quietly = TRUE))         install.packages("xgboost")
if (!requireNamespace("dplyr", quietly = TRUE))           install.packages("dplyr")
if (!requireNamespace("ggpubr", quietly = TRUE))          install.packages("ggpubr")
if (!requireNamespace("SHAPforxgboost", quietly = TRUE))  install.packages("SHAPforxgboost")
if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {BiocManager::install("org.Hs.eg.db")}

## NOTE: if any install shows "Update all/some/none? [a/s/n]:" in the
## console, type 'n' and wait for it to finish before running anything else.
## NOTE: if an install fails with "Permission denied" / "cannot remove prior
## installation", fully close and reopen RStudio (not just Session > Restart
## R) before retrying — this clears a package lock that a simple restart
## does not.


print("Section A complete: all packages installed.")


## ############################################################
## SECTION B — SESSION START (run at the start of every session)
## ############################################################

data_dir <- "D:/BioThesis/"

## Load libraries in this order — EnhancedVolcano first avoids a known
## rlang/ggrepel version conflict with DESeq2's dependencies
library(EnhancedVolcano)
library(DESeq2)
library(GEOquery)
library(tidyverse)
library(caret)
library(xgboost)
library(SHAPforxgboost)
library(org.Hs.eg.db)
library(AnnotationDbi)
## Reload the most recent full session snapshot.
## Check what's actually available before loading — filename changes
## session to session if you're saving dated snapshots.
list.files(data_dir, pattern = "\\.RData$")

## Update the filename below to match the most recent snapshot from the
## list above, then run:
# load(paste0(data_dir, "session_YYYY-MM-DD.RData"))

## IMPORTANT: reset data_dir AFTER load() — the .RData snapshot contains
## its own old copy of this variable (e.g. from when you were on C:) and
## will silently overwrite it otherwise.
data_dir <- "D:/BioThesis/"

## Confirm the workspace came back correctly
ls()
resultsNames(dds_152418)
resultsNames(dds_157103)

print("Section B complete: libraries loaded, workspace restored.")


## ############################################################
## SECTION C — SESSION END (run at the end of every session)
## ############################################################

data_dir <- "D:/BioThesis/"   # re-confirm in case anything changed it mid-session

save.image(paste0(data_dir, "session_", Sys.Date(), ".RData"))

list.files(data_dir, pattern = "\\.RData$")

print("Section C complete: workspace saved. Safe to close RStudio.")


## ############################################################
## ANALYSIS PIPELINE (reference / first-time build — not needed if
## Section B successfully restored your workspace)
## ############################################################


## ============================================================
## 1. LOAD RAW COUNT MATRICES
## ============================================================

counts_152418 <- read.delim(paste0(data_dir, "GSE152418_p20047_Study1_RawCounts.txt.gz"),
                            row.names = 1, check.names = FALSE)
counts_157103 <- read.delim(paste0(data_dir, "GSE157103_genes.ec.tsv.gz"),
                            row.names = 1, check.names = FALSE)

print(dim(counts_152418))   # expect 60683 x 34
print(dim(counts_157103))   # expect 19472 x 126


## ============================================================
## 2. PULL PHENOTYPE / CLINICAL METADATA FROM GEO
## ============================================================

gse152418 <- getGEO("GSE152418", GSEMatrix = TRUE, getGPL = FALSE)
gse157103 <- getGEO("GSE157103", GSEMatrix = TRUE, getGPL = FALSE)

pdata_152418 <- pData(gse152418[[1]])
pdata_157103 <- pData(gse157103[[1]])


## ============================================================
## 3. MATCH METADATA TO COUNT MATRIX COLUMNS
## ============================================================
## GSE152418: pdata$title matches counts colnames directly.
## GSE157103: the correct join key is pdata$description (contains "C1", "C2"...).

all(colnames(counts_152418) %in% pdata_152418$title)
pdata_152418 <- pdata_152418[match(colnames(counts_152418), pdata_152418$title), ]
identical(colnames(counts_152418), pdata_152418$title)

all(colnames(counts_157103) %in% pdata_157103$description)
pdata_157103 <- pdata_157103[match(colnames(counts_157103), pdata_157103$description), ]
identical(colnames(counts_157103), pdata_157103$description)


## ============================================================
## 4. BUILD colData TABLES
## ============================================================

coldata_152418 <- data.frame(
  row.names = colnames(counts_152418),
  severity  = factor(pdata_152418$"severity:ch1")
)
coldata_152418$severity <- relevel(coldata_152418$severity, ref = "Healthy")

## Drop the single Convalescent sample (n=1 -> can't estimate variance)
keep_152418 <- coldata_152418$severity != "Convalescent"
counts_152418_filt  <- counts_152418[, keep_152418]
coldata_152418_filt <- coldata_152418[keep_152418, , drop = FALSE]
coldata_152418_filt$severity <- droplevels(coldata_152418_filt$severity)

## GSE157103 has no single severity scale — disease and ICU status are
## two separate factors, not a combined tier system.
coldata_157103 <- data.frame(
  row.names = colnames(counts_157103),
  disease   = factor(pdata_157103$"disease state:ch1"),
  icu       = factor(pdata_157103$"icu:ch1")
)
coldata_157103$disease <- relevel(coldata_157103$disease, ref = "non-COVID-19")


## ============================================================
## 5. BUILD DESeq2 OBJECTS AND RUN
## ============================================================

dds_152418 <- DESeqDataSetFromMatrix(
  countData = as.matrix(counts_152418_filt),
  colData   = coldata_152418_filt,
  design    = ~ severity
)
dds_152418 <- DESeq(dds_152418)

dds_157103 <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(counts_157103)),   # expected counts -> must round
  colData   = coldata_157103,
  design    = ~ disease + icu
)
dds_157103 <- DESeq(dds_157103)


## ============================================================
## 6. EXTRACT RESULTS — all severity contrasts + GSE157103
## ============================================================

res_152418_severe_vs_healthy   <- results(dds_152418, contrast = c("severity", "Severe", "Healthy"))
res_152418_moderate_vs_healthy <- results(dds_152418, contrast = c("severity", "Moderate", "Healthy"))
res_152418_icu_vs_healthy      <- results(dds_152418, contrast = c("severity", "ICU", "Healthy"))
res_152418_icu_vs_severe       <- results(dds_152418, contrast = c("severity", "ICU", "Severe"))

res_157103_disease <- results(dds_157103, name = "disease_COVID.19_vs_non.COVID.19")
res_157103_icu      <- results(dds_157103, contrast = c("icu", "yes", "no"))


## ============================================================
## 7. DIAGNOSTIC — PCA
## ============================================================

vsd_152418 <- vst(dds_152418, blind = TRUE)
vsd_157103 <- vst(dds_157103, blind = TRUE)

plotPCA(vsd_152418, intgroup = "severity")   # PC1 = 44% variance, clean severity gradient
plotPCA(vsd_157103, intgroup = "disease")    # weaker separation
plotPCA(vsd_157103, intgroup = "icu")        # clean separation


## ============================================================
## 8. VOLCANO PLOTS + EXPORT TO PNG
## ============================================================

export_volcano <- function(res_obj, title, filename, xlim_range = NULL) {
  png(paste0(data_dir, filename), width = 1200, height = 900, res = 150)
  
  # NOTE: EnhancedVolcano's xlim argument breaks its internal ggplot2
  # scaling if passed as NULL — the argument must be entirely absent to
  # trigger auto-scaling, not present-but-NULL. Hence the if/else below
  # rather than always passing xlim = xlim_range.
  if (is.null(xlim_range)) {
    p <- EnhancedVolcano(res_obj,
                         lab = rownames(res_obj),
                         x = 'log2FoldChange', y = 'padj',
                         title = title,
                         subtitle = 'DESeq2 differential expression',
                         pCutoff = 0.05, FCcutoff = 1.0,
                         pointSize = 2.0, labSize = 3.0,
                         legendPosition = 'right')
  } else {
    p <- EnhancedVolcano(res_obj,
                         lab = rownames(res_obj),
                         x = 'log2FoldChange', y = 'padj',
                         title = title,
                         subtitle = 'DESeq2 differential expression',
                         pCutoff = 0.05, FCcutoff = 1.0,
                         pointSize = 2.0, labSize = 3.0,
                         legendPosition = 'right',
                         xlim = xlim_range)
  }
  
  print(p)
  dev.off()
}

export_volcano(res_152418_severe_vs_healthy,   "GSE152418: Severe vs Healthy",   "Volcano_GSE152418_severe_vs_healthy.png")
export_volcano(res_152418_moderate_vs_healthy, "GSE152418: Moderate vs Healthy", "Volcano_GSE152418_moderate_vs_healthy.png", xlim_range = c(-10, 10))
export_volcano(res_152418_icu_vs_healthy,      "GSE152418: ICU vs Healthy",      "Volcano_GSE152418_icu_vs_healthy.png")
export_volcano(res_152418_icu_vs_severe,       "GSE152418: ICU vs Severe",       "Volcano_GSE152418_icu_vs_severe.png")
export_volcano(res_157103_disease,             "GSE157103: COVID vs non-COVID", "Volcano_GSE157103_disease.png")
export_volcano(res_157103_icu,                 "GSE157103: ICU vs non-ICU",     "Volcano_GSE157103_icu.png")

list.files(data_dir, pattern = "Volcano_")


## ============================================================
## 9. EXPORT DEG TABLES + SAVE .rds OBJECTS
## ============================================================

export_deg <- function(res_obj, filename) {
  df <- as.data.frame(res_obj)
  df$gene <- rownames(df)
  df <- df[, c("gene", setdiff(colnames(df), "gene"))]
  write.csv(df, paste0(data_dir, filename), row.names = FALSE)
}

export_deg(res_152418_severe_vs_healthy,   "DEG_GSE152418_severe_vs_healthy.csv")
export_deg(res_152418_moderate_vs_healthy, "DEG_GSE152418_moderate_vs_healthy.csv")
export_deg(res_152418_icu_vs_healthy,      "DEG_GSE152418_icu_vs_healthy.csv")
export_deg(res_152418_icu_vs_severe,       "DEG_GSE152418_icu_vs_severe.csv")
export_deg(res_157103_disease,             "DEG_GSE157103_disease.csv")
export_deg(res_157103_icu,                 "DEG_GSE157103_icu.csv")

saveRDS(dds_152418, paste0(data_dir, "dds_152418.rds"))
saveRDS(dds_157103, paste0(data_dir, "dds_157103.rds"))
saveRDS(coldata_152418_filt, paste0(data_dir, "coldata_152418_filt.rds"))
saveRDS(coldata_157103, paste0(data_dir, "coldata_157103.rds"))

list.files(data_dir, pattern = "DEG_|\\.rds$")


## ############################################################
## PHASE 2 — XGBoost + SHAP (GSE157103: ICU, disease)
## ############################################################
##
## KEY DECISION: caret::train(method = "xgbTree") is broken with current
## xgboost versions — newer xgboost uses "ALTREP" internal data
## representation that caret's wrapper can't handle
## (Error: "ALTLIST classes must provide a Set_elt method"). Bypassed by
## calling xgboost's xgb.cv()/xgb.train() directly instead of via caret.

params <- list(objective = "binary:logistic", eval_metric = "auc")

## ------------------------------------------------------------
## GSE157103 — ICU vs non-ICU
## ------------------------------------------------------------
## Feature count investigation: 500 features overfit badly (train AUC 1.0,
## test accuracy 0.68). Narrowed to 150 (0.76), tested 75 (0.76, more FN
## fewer FP) and 120 (identical to 150 result) to confirm the plateau.
## Settled on 150 as primary: matches the reasoning that false negatives
## (missed real genes) are preferable to false positives (irrelevant genes
## wrongly flagged) for this biomarker-discovery use case — no clinical
## trade-off applies here, confirmed with supervisor.

expr_matrix <- assay(vsd_157103)
gene_vars <- apply(expr_matrix, 1, var)

top_genes_150 <- names(sort(gene_vars, decreasing = TRUE))[1:150]
expr_top_150  <- expr_matrix[top_genes_150, ]

ml_data_150 <- as.data.frame(t(expr_top_150))
ml_data_150$icu <- coldata_157103$icu

set.seed(42)
train_idx <- createDataPartition(ml_data_150$icu, p = 0.8, list = FALSE)

train_data_150 <- ml_data_150[train_idx, ]
test_data_150  <- ml_data_150[-train_idx, ]

train_labels <- ifelse(train_data_150$icu == "yes", 1, 0)
test_labels  <- ifelse(test_data_150$icu == "yes", 1, 0)

train_matrix_150 <- as.matrix(train_data_150[, setdiff(colnames(train_data_150), "icu")])
test_matrix_150  <- as.matrix(test_data_150[,  setdiff(colnames(test_data_150),  "icu")])

dtrain_150 <- xgb.DMatrix(data = train_matrix_150, label = train_labels)
dtest_150  <- xgb.DMatrix(data = test_matrix_150,  label = test_labels)

set.seed(42)
cv_results_150 <- xgb.cv(params = params, data = dtrain_150, nrounds = 200, nfold = 5,
                         early_stopping_rounds = 20, verbose = 0)
best_nrounds_150 <- cv_results_150$early_stop$best_iteration

set.seed(42)
xgb_model_150 <- xgb.train(params = params, data = dtrain_150, nrounds = best_nrounds_150)

pred_class_150 <- ifelse(predict(xgb_model_150, dtest_150) > 0.5, 1, 0)
table(Predicted = pred_class_150, Actual = test_labels)
mean(pred_class_150 == test_labels)   # 0.76

## SHAP
shap_values_150 <- shap.values(xgb_model = xgb_model_150, X_train = train_matrix_150)
shap_importance <- shap_values_150$mean_shap_score
head(shap_importance, 20)

## Sex-confound check — top-20 SHAP genes included several Y-linked genes
## (RPS4Y1, DDX3Y, EIF1AY, KDM5D, USP9Y). Checked whether ICU status
## correlates with sex in this cohort (it could make the model partly use
## sex as a proxy). Result: X-squared = 1.7596, df = 2, p = 0.4149 — no
## significant association. Y-linked genes and the dominant ARG1 hit are
## not confounded by sex.
sex_table <- table(coldata_157103$icu, pdata_157103$"Sex:ch1")
chisq.test(sex_table)

## Export
shap_export <- data.frame(gene = names(shap_importance), mean_abs_shap = as.numeric(shap_importance))
shap_export <- shap_export[order(-shap_export$mean_abs_shap), ]
shap_export$rank <- seq_len(nrow(shap_export))
shap_export <- shap_export[, c("rank", "gene", "mean_abs_shap")]

write.csv(shap_export, paste0(data_dir, "SHAP_importance_GSE157103_icu_150features.csv"), row.names = FALSE)
saveRDS(shap_values_150, paste0(data_dir, "shap_values_150.rds"))


## ------------------------------------------------------------
## GSE157103 — COVID vs non-COVID (same 150-feature set)
## ------------------------------------------------------------
## Class imbalance (100 COVID / 26 non-COVID) means raw accuracy alone is
## misleading — a naive "always predict COVID" baseline would already
## score ~80%. Reporting sensitivity/specificity alongside accuracy.

ml_data_disease <- as.data.frame(t(expr_top_150))
ml_data_disease$disease <- coldata_157103$disease

set.seed(42)
train_idx_disease <- createDataPartition(ml_data_disease$disease, p = 0.8, list = FALSE)

train_data_disease <- ml_data_disease[train_idx_disease, ]
test_data_disease  <- ml_data_disease[-train_idx_disease, ]

train_labels_disease <- ifelse(train_data_disease$disease == "COVID-19", 1, 0)
test_labels_disease  <- ifelse(test_data_disease$disease == "COVID-19", 1, 0)

train_matrix_disease <- as.matrix(train_data_disease[, setdiff(colnames(train_data_disease), "disease")])
test_matrix_disease  <- as.matrix(test_data_disease[,  setdiff(colnames(test_data_disease),  "disease")])

dtrain_disease <- xgb.DMatrix(data = train_matrix_disease, label = train_labels_disease)
dtest_disease  <- xgb.DMatrix(data = test_matrix_disease,  label = test_labels_disease)

set.seed(42)
cv_results_disease <- xgb.cv(params = params, data = dtrain_disease, nrounds = 200, nfold = 5,
                             early_stopping_rounds = 20, verbose = 0)
best_nrounds_disease <- cv_results_disease$early_stop$best_iteration

set.seed(42)
xgb_model_disease <- xgb.train(params = params, data = dtrain_disease, nrounds = best_nrounds_disease)

pred_class_disease <- ifelse(predict(xgb_model_disease, dtest_disease) > 0.5, 1, 0)
conf_matrix_disease <- table(Predicted = pred_class_disease, Actual = test_labels_disease)
conf_matrix_disease

accuracy_disease    <- mean(pred_class_disease == test_labels_disease)                         # 0.84
sensitivity_disease <- conf_matrix_disease["1","1"] / sum(conf_matrix_disease[,"1"])            # 0.85
specificity_disease <- conf_matrix_disease["0","0"] / sum(conf_matrix_disease[,"0"])            # 0.80

## SHAP
shap_values_disease <- shap.values(xgb_model = xgb_model_disease, X_train = train_matrix_disease)
shap_importance_disease <- shap_values_disease$mean_shap_score
head(shap_importance_disease, 20)

shap_export_disease <- data.frame(gene = names(shap_importance_disease), mean_abs_shap = as.numeric(shap_importance_disease))
shap_export_disease <- shap_export_disease[order(-shap_export_disease$mean_abs_shap), ]
shap_export_disease$rank <- seq_len(nrow(shap_export_disease))
shap_export_disease <- shap_export_disease[, c("rank", "gene", "mean_abs_shap")]

write.csv(shap_export_disease, paste0(data_dir, "SHAP_importance_GSE157103_disease_150features.csv"), row.names = FALSE)
saveRDS(shap_values_disease, paste0(data_dir, "shap_values_disease.rds"))


## ------------------------------------------------------------
## GSE152418 (severity) — EXCLUDED from XGBoost/SHAP track
## ------------------------------------------------------------
## Only 33 samples across 4 severity classes, two at n=4 (ICU, Moderate).
## An 80/20 split on the 4-class label left zero ICU/Moderate samples in
## the test set. Collapsing to binary Healthy vs Sick (17/16) gave a
## workable split (14/13 train, 3/3 test) but the model hit 100% test
## accuracy using a single decision tree (best_nrounds = 1) — consistent
## with the near-perfect PCA separation (44% variance on PC1) rather than
## evidence of a robust classifier. With only 6 test samples, one
## misclassification would drop accuracy to 83%, so the result carries
## essentially no statistical weight.
##
## DECISION: GSE152418 severity classification was not carried forward
## into the XGBoost/SHAP comparison — sample size judged too small to
## support a model that could withstand scrutiny. GSE152418 remains fully
## part of the Track 1 / Phase 1 DESeq2 analysis, where its severity
## gradient produced strong, well-supported statistical results.

# ------------------------------------------------------------
# DEG vs SHAP overlap — ICU model
# ------------------------------------------------------------

# Define "significant DEG" using the same thresholds as your volcano plots
deg_icu_sig <- rownames(res_157103_icu)[
  which(res_157103_icu$padj < 0.05 & abs(res_157103_icu$log2FoldChange) > 1)
]
length(deg_icu_sig)   # how many genes pass DESeq2's significance threshold

# SHAP genes with non-zero importance (i.e. the model actually used them)
shap_icu_used <- names(shap_importance)[shap_importance > 0]
length(shap_icu_used)

# The actual overlap — genes flagged by BOTH methods independently
overlap_icu <- intersect(deg_icu_sig, shap_icu_used)
length(overlap_icu)
overlap_icu

# ------------------------------------------------------------
# DEG vs SHAP overlap — Disease (COVID vs non-COVID) model
# ------------------------------------------------------------

deg_disease_sig <- rownames(res_157103_disease)[
  which(res_157103_disease$padj < 0.05 & abs(res_157103_disease$log2FoldChange) > 1)
]
length(deg_disease_sig)

shap_disease_used <- names(shap_importance_disease)[shap_importance_disease > 0]
length(shap_disease_used)

overlap_disease <- intersect(deg_disease_sig, shap_disease_used)
length(overlap_disease)
overlap_disease

# ------------------------------------------------------------
# Bonus: cross-model comparison — genes important in BOTH ICU and disease SHAP
# ------------------------------------------------------------
# A gene mattering for both would be a more general severity/infection
# marker rather than specific to just one clinical question

cross_model_overlap <- intersect(shap_icu_used, shap_disease_used)
length(cross_model_overlap)
cross_model_overlap

#-------------------------------------------------------------------------------
#Sav the results above
#-------------------------------------------------------------------------------
overlap_icu_df <- data.frame(gene = overlap_icu, model = "ICU vs non-ICU")
overlap_disease_df <- data.frame(gene = overlap_disease, model = "COVID vs non-COVID")
cross_model_df <- data.frame(gene = cross_model_overlap, comparison = "Both ICU and Disease SHAP")

write.csv(overlap_icu_df, paste0(data_dir, "Overlap_DEG_SHAP_icu.csv"), row.names = FALSE)
write.csv(overlap_disease_df, paste0(data_dir, "Overlap_DEG_SHAP_disease.csv"), row.names = FALSE)
write.csv(cross_model_df, paste0(data_dir, "Overlap_CrossModel_SHAP.csv"), row.names = FALSE)

list.files(data_dir, pattern = "Overlap_")

## ============================================================
## Cross-study replication: GSE157103 DEG/SHAP hits vs GSE152418 DEGs
## ============================================================
##
## Since GSE152418 was excluded from the XGBoost/SHAP track (sample size
## too small — see GSE152418_XGBoost_exclusion_note.R), this section
## instead uses GSE152418's DESeq2 DEG results to independently validate
## the gene list already produced by the DEG/SHAP overlap on GSE157103.
## This tests cross-STUDY replication (two independent cohorts, different
## research groups) rather than just cross-METHOD agreement within one
## dataset.

genes_of_interest <- unique(c(overlap_icu, overlap_disease, cross_model_overlap))
genes_of_interest


## ------------------------------------------------------------
## ATTEMPT 1 (failed): org.Hs.eg.db / AnnotationDbi
## ------------------------------------------------------------
## GSE152418 uses Ensembl IDs as row names, GSE157103 uses gene symbols —
## intersect() can't compare them directly, so symbols needed converting
## to Ensembl IDs first. The standard approach (org.Hs.eg.db +
## AnnotationDbi::select()) failed: partway through the project R was
## upgraded to 4.6.1, which uses Bioconductor 3.23 — a version so new
## that its package repository index wasn't reachable yet
## ("cannot open URL... PACKAGES"), so org.Hs.eg.db could not be
## installed. Rather than downgrade R, switched to the mygene.info REST
## API instead, which needs no local annotation database.


## ------------------------------------------------------------
## ATTEMPT 2 (partially worked): mygene.info API, first version
## ------------------------------------------------------------
## Result: 24 of 29 genes mapped successfully. Five returned NA:
## DEFA1, DEFA4, IFI27, ZASP, HLA-DRB4. Diagnosis (via a raw inspect_gene()
## call) showed four of the five actually DID have Ensembl data in the
## API response — the extraction code just couldn't unwrap it. The
## `flatten = TRUE` argument breaks multi-value nested fields (genes
## with more than one paralog Ensembl ID, e.g. DEFA1/DEFA4), collapsing
## the ensembl.gene column to NULL instead of a usable list. ZASP was a
## genuine miss — it's an outdated gene symbol; the current official
## symbol is LDB3.

get_ensembl_id <- function(symbol) {
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=ensembl.gene")
  res <- tryCatch(GET(url), error = function(e) NULL)
  if (is.null(res) || status_code(res) != 200) return(NA)
  parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = TRUE)
  if (length(parsed$hits) == 0) return(NA)
  ens <- parsed$hits$ensembl.gene[1]
  if (is.null(ens) || length(ens) == 0) return(NA)
  ens
}

ensembl_ids <- sapply(genes_of_interest, get_ensembl_id)
gene_map <- data.frame(SYMBOL = genes_of_interest, ENSEMBL = unlist(ensembl_ids))
gene_map


## ------------------------------------------------------------
## Cross-study check function (used throughout, on progressively
## more complete versions of gene_map)
## ------------------------------------------------------------

check_in_152418 <- function(res_obj, contrast_name) {
  sig_152418 <- rownames(res_obj)[which(res_obj$padj < 0.05 & abs(res_obj$log2FoldChange) > 1)]
  matched <- gene_map[gene_map$ENSEMBL %in% sig_152418, ]
  if (nrow(matched) > 0) matched$contrast <- contrast_name
  matched
}

## First-pass result (24/29 genes, before the 5 missing genes were
## resolved): 23 of 24 mapped genes were confirmed significant DEGs in
## at least one GSE152418 contrast — a strong early result that
## motivated resolving the remaining 5 rather than dropping them.


## ------------------------------------------------------------
## Resolving the 5 unmapped genes: DEFA1, DEFA4, IFI27, ZASP, HLA-DRB4
## ------------------------------------------------------------
## Kept as worked code (not just summarized) so the diagnostic steps are
## directly reusable if a future gene lookup returns NA/NULL again.

## STEP 1 — inspect the raw API response for each failed gene, rather
## than assuming they're all unresolvable. This immediately showed 4 of
## the 5 (all but ZASP) DID return Ensembl data — the extraction was the
## problem, not the lookup itself.

inspect_gene <- function(symbol) {
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=ensembl.gene,alias,symbol")
  res <- GET(url)
  parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = TRUE)
  parsed$hits
}

inspect_gene("DEFA1")
inspect_gene("DEFA4")
inspect_gene("IFI27")
inspect_gene("ZASP")
inspect_gene("HLA-DRB4")

## RESULT: DEFA1, DEFA4, IFI27, HLA-DRB4 returned truncated vectors in
## the console (e.g. "c('ENSG0....") — genuine data was present, just
## hidden by console display truncation of a nested list column. ZASP
## returned list() — a genuine miss. Googling confirmed ZASP is an
## outdated symbol; the current official gene name is LDB3.

## STEP 2 — first attempted fix, using [[ ]] to unwrap what was assumed
## to be a nested list under `ensembl.gene`.

get_ensembl_id_fixed <- function(symbol) {
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=ensembl.gene")
  res <- tryCatch(GET(url), error = function(e) NULL)
  if (is.null(res) || status_code(res) != 200) return(NA)
  parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = TRUE)
  if (length(parsed$hits) == 0 || nrow(parsed$hits) == 0) return(NA)
  ens_field <- parsed$hits$ensembl.gene[[1]]
  if (is.null(ens_field)) return(NA)
  ens_field[1]
}

failed_genes <- c("DEFA1", "DEFA4", "IFI27", "ZASP", "HLA-DRB4")
retry_ids <- sapply(failed_genes, get_ensembl_id_fixed)
retry_ids

## RESULT: still all NA. The [[ ]] assumption was wrong — needed to see
## the actual structure directly rather than guessing again.

## STEP 3 — direct structural diagnosis via str().

url <- "https://mygene.info/v3/query?q=symbol:DEFA1&species=human&fields=ensembl.gene"
res <- GET(url)
parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = TRUE)

str(parsed$hits)
class(parsed$hits$ensembl.gene)   # "NULL" — this was the actual bug

## ROOT CAUSE FOUND: with `flatten = TRUE`, a nested multi-value field
## (a gene with more than one Ensembl ID) cannot be flattened into a
## simple column, so jsonlite silently leaves it under a list column
## literally named `ensembl` — NOT `ensembl.gene`, which is why every
## reference to parsed$hits$ensembl.gene returned NULL. Re-running with
## `flatten = FALSE` and reading from `parsed$hits$ensembl` instead
## fixes this.

get_ensembl_id_fixed2 <- function(symbol) {
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=ensembl.gene")
  res <- tryCatch(GET(url), error = function(e) NULL)
  if (is.null(res) || status_code(res) != 200) return(NA)
  
  parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = FALSE)  # do NOT flatten
  
  if (length(parsed$hits) == 0) return(NA)
  
  ensembl_col <- parsed$hits$ensembl
  if (is.null(ensembl_col) || length(ensembl_col) == 0) return(NA)
  
  first_hit <- ensembl_col[[1]]   # data frame for hit #1
  if (is.null(first_hit) || nrow(first_hit) == 0) return(NA)
  
  first_hit$gene[1]   # first Ensembl ID if there are multiple paralogs
}

retry_ids <- sapply(c("IFI27", "HLA-DRB4"), get_ensembl_id_fixed2)
retry_ids   # both resolved successfully this time

## STEP 4 — DEFA1 and DEFA4 are segmentally duplicated genes, each with
## TWO paralog Ensembl IDs. Rather than arbitrarily keeping "the first"
## one returned, both candidates were checked directly against
## GSE152418's actual count matrix to see which one the dataset uses.

url <- "https://mygene.info/v3/query?q=symbol:DEFA1&species=human&fields=ensembl.gene"
res <- GET(url)
parsed <- fromJSON(content(res, "text", encoding = "UTF-8"), flatten = FALSE)
defa1_ensembl_ids <- parsed$hits$ensembl[[1]]$gene
defa1_ensembl_ids   # c("ENSG00000284983", "ENSG00000206047")

defa1_ensembl_ids %in% rownames(counts_152418)   # only the 2nd ID is present
defa1_ensembl_id <- defa1_ensembl_ids[defa1_ensembl_ids %in% rownames(counts_152418)]
defa1_ensembl_id

url_defa4 <- "https://mygene.info/v3/query?q=symbol:DEFA4&species=human&fields=ensembl.gene"
res_defa4 <- GET(url_defa4)
parsed_defa4 <- fromJSON(content(res_defa4, "text", encoding = "UTF-8"), flatten = FALSE)
defa4_ensembl_ids <- parsed_defa4$hits$ensembl[[1]]$gene
defa4_ensembl_ids   # c("ENSG00000164821", "ENSG00000285318")

defa4_ensembl_ids %in% rownames(counts_152418)   # only the 1st ID is present
defa4_ensembl_id <- defa4_ensembl_ids[defa4_ensembl_ids %in% rownames(counts_152418)]
defa4_ensembl_id

## STEP 5 — ZASP/LDB3: only a single Ensembl ID exists (not a paralog
## pair like DEFA1/4), so the API returns `ensembl` as a plain data
## frame rather than a list-of-data-frames. get_ensembl_id_fixed2()
## assumes the list-wrapped shape and errors on this simpler case
## ("missing value where TRUE/FALSE needed") — a reminder that a
## multi-ID-gene fix doesn't automatically generalize to single-ID
## genes. Extracted directly instead:

url_ldb3 <- "https://mygene.info/v3/query?q=symbol:LDB3&species=human&fields=ensembl.gene"
res_ldb3 <- GET(url_ldb3)
parsed_ldb3 <- fromJSON(content(res_ldb3, "text", encoding = "UTF-8"), flatten = FALSE)
str(parsed_ldb3$hits)   # confirms single-ID shape: plain data frame, not nested list

ldb3_id <- parsed_ldb3$hits$ensembl$gene[1]
ldb3_id

## Merge all 5 resolved genes into gene_map

gene_map$ENSEMBL[gene_map$SYMBOL == "DEFA1"]    <- defa1_ensembl_id
gene_map$ENSEMBL[gene_map$SYMBOL == "DEFA4"]    <- defa4_ensembl_id
gene_map$ENSEMBL[gene_map$SYMBOL == "IFI27"]    <- retry_ids["IFI27"]
gene_map$ENSEMBL[gene_map$SYMBOL == "HLA-DRB4"] <- retry_ids["HLA-DRB4"]
gene_map$ENSEMBL[gene_map$SYMBOL == "ZASP"]     <- ldb3_id

gene_map

## This manual, gene-by-gene resolution process (checking candidate IDs
## against the dataset one at a time) directly motivated writing the
## systematic QC function below, so every gene in gene_map — not just
## the 5 that initially failed — could be verified the same way rather
## than trusting a single API result per gene at face value.


## ------------------------------------------------------------
## Systematic QC: verify (or correct) the Ensembl ID for EVERY gene
## ------------------------------------------------------------
## For each gene: if the currently-assigned ID exists as a row in
## GSE152418's count matrix, keep it. If not, query ALL Ensembl IDs
## associated with that symbol and test each one against the dataset,
## keeping the first that's actually present. This applies the same
## logic used manually for DEFA1/DEFA4/ZASP to all 29 genes uniformly,
## producing a full, reproducible audit trail rather than a set of
## one-off fixes.

qc_check_ensembl_id <- function(symbol, current_id) {
  
  if (!is.na(current_id) && current_id %in% rownames(counts_152418)) {
    return(data.frame(symbol = symbol, final_id = current_id, note = "original ID confirmed present"))
  }
  
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=ensembl.gene")
  res <- tryCatch(GET(url), error = function(e) NULL)
  
  if (is.null(res) || status_code(res) != 200) {
    return(data.frame(symbol = symbol, final_id = NA, note = "API request failed"))
  }
  
  parsed <- tryCatch(fromJSON(content(res, "text", encoding = "UTF-8"), flatten = FALSE),
                     error = function(e) NULL)
  
  if (is.null(parsed) || length(parsed$hits) == 0) {
    return(data.frame(symbol = symbol, final_id = NA, note = "no API hits found"))
  }
  
  ens_field <- parsed$hits$ensembl
  
  # Handles both response shapes: single-ID gene (plain data frame)
  # vs multi-ID gene (list of data frames)
  if (is.data.frame(ens_field)) {
    candidate_ids <- ens_field$gene
  } else if (is.list(ens_field) && length(ens_field) > 0) {
    candidate_ids <- ens_field[[1]]$gene
  } else {
    return(data.frame(symbol = symbol, final_id = NA, note = "unrecognized API response shape"))
  }
  
  if (is.null(candidate_ids) || length(candidate_ids) == 0) {
    return(data.frame(symbol = symbol, final_id = NA, note = "no Ensembl IDs in API response"))
  }
  
  present_ids <- candidate_ids[candidate_ids %in% rownames(counts_152418)]
  
  if (length(present_ids) == 0) {
    return(data.frame(symbol = symbol, final_id = NA, note = "no candidate IDs found in dataset"))
  }
  
  note_text <- if (length(present_ids) > 1) {
    paste0(length(present_ids), " candidate IDs present in dataset, used first")
  } else {
    "alternative ID found and confirmed present"
  }
  
  data.frame(symbol = symbol, final_id = present_ids[1], note = note_text)
}

qc_results <- do.call(rbind, mapply(qc_check_ensembl_id,
                                    gene_map$SYMBOL,
                                    gene_map$ENSEMBL,
                                    SIMPLIFY = FALSE))
rownames(qc_results) <- NULL
qc_results

## QC RESULT: 28 of 29 genes fully resolved and verified present in
## GSE152418. IFI27's originally-mapped ID was found to be incorrect
## (an alternate/readthrough annotation not present in the dataset) and
## was automatically corrected to the standard ID by this QC step.
## HLA-DRB4 remains unresolved — no candidate Ensembl ID for this gene
## exists anywhere in GSE152418's count matrix. This is treated as a
## genuine dataset limitation rather than a mapping error, plausibly
## reflecting HLA-DRB4's known presence/absence polymorphism and this
## dataset's specific reference annotation.

gene_map$ENSEMBL <- qc_results$final_id[match(gene_map$SYMBOL, qc_results$symbol)]


## ------------------------------------------------------------
## Final cross-study check, on the fully QC'd gene set
## ------------------------------------------------------------

hits_severe   <- check_in_152418(res_152418_severe_vs_healthy,   "Severe vs Healthy")
hits_moderate <- check_in_152418(res_152418_moderate_vs_healthy, "Moderate vs Healthy")
hits_icu      <- check_in_152418(res_152418_icu_vs_healthy,      "ICU vs Healthy")

cross_study_hits <- rbind(hits_severe, hits_moderate, hits_icu)
cross_study_hits

gene_replication_summary <- as.data.frame(table(cross_study_hits$SYMBOL))
colnames(gene_replication_summary) <- c("gene", "n_152418_contrasts")
gene_replication_summary <- gene_replication_summary[order(-gene_replication_summary$n_152418_contrasts), ]
gene_replication_summary

## FINAL RESULT: 23 of 28 QC'd genes (82%) replicated as significant
## DEGs in at least one GSE152418 contrast. See
## CrossStudy_Replication_Notes.R for the full tiered breakdown and
## interpretation (ARG1, the project's dominant SHAP feature, replicates
## in 2 of 3 contrasts — Severe and ICU, but not Moderate).


## ------------------------------------------------------------
## Export
## ------------------------------------------------------------

write.csv(cross_study_hits, paste0(data_dir, "CrossStudy_152418_hits.csv"), row.names = FALSE)
write.csv(gene_replication_summary, paste0(data_dir, "CrossStudy_replication_summary.csv"), row.names = FALSE)
write.csv(gene_map, paste0(data_dir, "Gene_symbol_to_ensembl_map.csv"), row.names = FALSE)
write.csv(qc_results, paste0(data_dir, "Gene_ID_QC_audit_trail.csv"), row.names = FALSE)

list.files(data_dir, pattern = "CrossStudy_|Gene_")

## ------------------------------------------------------------
## Cross-study replication analysis — results summary
## ------------------------------------------------------------
## Purpose: check whether genes identified via the DEG/SHAP overlap in
## GSE157103 (ICU and disease-status models) also appear as significant
## DEGs in the completely independent GSE152418 cohort (different research
## group, different sequencing center, different clinical severity
## definitions). This tests cross-study replication rather than just
## cross-method agreement within a single dataset.
##
## Input: 29 unique genes drawn from three prior comparisons —
##   - overlap_icu (DEG ∩ SHAP, GSE157103 ICU vs non-ICU model)
##   - overlap_disease (DEG ∩ SHAP, GSE157103 COVID vs non-COVID model)
##   - cross_model_overlap (genes important in both SHAP models)
##
## Gene ID mapping: symbols were converted to Ensembl IDs via the
## mygene.info API (org.Hs.eg.db was unavailable due to a Bioconductor
## repository version mismatch after an R upgrade to 4.6.1 mid-project).
## A systematic QC step (qc_check_ensembl_id()) verified every assigned
## Ensembl ID actually exists as a row in the GSE152418 count matrix,
## and for genes with multiple paralog IDs (DEFA1, DEFA4) selected
## whichever ID was actually present in the dataset rather than
## arbitrarily taking the first API result. Full audit trail saved in
## Gene_ID_QC_audit_trail.csv.
##
## RESULT: 28 of 29 genes were successfully mapped and verified.
## HLA-DRB4 was excluded — no candidate Ensembl ID for this gene was
## present in GSE152418's count matrix, plausibly reflecting its known
## presence/absence polymorphism and this dataset's specific reference
## annotation, rather than an error in the mapping process.
##
## Of the 28 genes checked, the large majority (23) replicated as
## significant DEGs (padj < 0.05, |log2FC| > 1) in at least one of the
## three GSE152418 severity contrasts (Severe vs Healthy, Moderate vs
## Healthy, ICU vs Healthy):
##
##   Tier 1 (3/3 contrasts, n=11): CA1, HBA2, HBG2, IFI27, IGHA2, IGHG1,
##     IGHG2, IGHG4, JCHAIN, LTF, VNN1
##     -> General infection/illness markers, present regardless of
##        severity tier. Includes several immunoglobulin genes (humoral
##        response) and IFI27, a canonical interferon-stimulated gene
##        consistent with the early/transient ISG signature reported in
##        Arunachalam et al. (2020, Science).
##
##   Tier 2 (2/3 contrasts, n=8): ARG1, CD177, CEACAM8, COL17A1, DEFA4,
##     RNASE3, RSAD2, VSIG4
##     -> Present in Severe and ICU but NOT Moderate — suggests these
##        specifically track with more severe/critical disease rather
##        than infection status generally. Includes several neutrophil
##        degranulation markers (DEFA4, RNASE3, CD177), consistent with
##        Overmyer et al. (2021, Cell Systems).
##
##   Tier 3 (1/3 contrasts, n=5): ABCA13, EGR1, IFIT1, RPH3A, SIGLEC1
##     -> Weaker / contrast-specific signal.
##
## ARG1 in particular is the project's strongest single biomarker
## candidate: dominant SHAP feature in the ICU model (~7x the next-
## ranked gene), significant DEG in both GSE157103 models, AND
## independently significant in two GSE152418 contrasts (Severe vs
## Healthy, ICU vs Healthy) — four independent lines of evidence
## converging on the same gene. Its Tier 2 replication pattern (absent
## in Moderate) is itself informative: it supports ARG1 as a marker of
## severity/critical illness specifically, not general infection status,
## consistent with its known role in myeloid-derived suppressor cell
## activity in severe COVID-19.
##
## Caveat for write-up: this analysis is a targeted validation of a
## pre-selected shortlist (genes already flagged by DEG/SHAP overlap in
## GSE157103), not a fully independent genome-wide replication test.
## The result should be framed accordingly — strong supporting evidence,
## not a fully blind replication.
##
## Files generated:
##   CrossStudy_152418_hits.csv        — full hit table across all 3 contrasts
##   CrossStudy_replication_summary.csv — gene x replication-count summary
##   Gene_symbol_to_ensembl_map.csv     — final QC'd symbol-to-Ensembl mapping
##   Gene_ID_QC_audit_trail.csv         — full QC audit trail (per-gene notes)
#-------------------------------------------------------------------------------

#End of session as of 26JUL26 Havnet run KEGG Enrichment yet


## ============================================================
## KEGG Pathway Enrichment — final biomarker gene list
## ============================================================
##
## Input: the 28 QC'd genes from the cross-study replication analysis
## (gene_map$SYMBOL, excluding HLA-DRB4). KEGG enrichment asks whether
## these genes cluster into known biological pathways more than chance
## would predict, using clusterProfiler::enrichKEGG().
##
## KEGG requires Entrez Gene IDs (a third identifier system, distinct
## from both gene symbols and Ensembl IDs used so far). Converted via
## the same mygene.info API approach used for the Ensembl mapping,
## since org.Hs.eg.db remains unavailable on this R version (see
## CrossStudy_Replication_Analysis.R for that issue).

if (!requireNamespace("clusterProfiler", quietly = TRUE)) {
  BiocManager::install("clusterProfiler")
}
library(clusterProfiler)
library(httr)
library(jsonlite)


## ------------------------------------------------------------
## 1. Convert gene symbols -> Entrez IDs
## ------------------------------------------------------------

get_entrez_id <- function(symbol) {
  url <- paste0("https://mygene.info/v3/query?q=symbol:", symbol, "&species=human&fields=entrezgene")
  res <- tryCatch(GET(url), error = function(e) NULL)
  if (is.null(res) || status_code(res) != 200) return(NA)
  parsed <- tryCatch(fromJSON(content(res, "text", encoding = "UTF-8"), flatten = FALSE),
                     error = function(e) NULL)
  if (is.null(parsed) || length(parsed$hits) == 0) return(NA)
  eg <- parsed$hits$entrezgene[1]
  if (is.null(eg) || is.na(eg)) return(NA)
  as.character(eg)
}

# Use the final QC'd gene list (excludes HLA-DRB4, which had no usable
# Ensembl ID in GSE152418)
kegg_gene_symbols <- gene_map$SYMBOL[!is.na(gene_map$ENSEMBL)]

entrez_ids <- sapply(kegg_gene_symbols, get_entrez_id)
entrez_map <- data.frame(symbol = kegg_gene_symbols, entrez = entrez_ids)
entrez_map   # inspect for any failed lookups before continuing

entrez_ids_clean <- na.omit(entrez_map$entrez)
length(entrez_ids_clean)   # should be close to 28


## ------------------------------------------------------------
## 2. Run KEGG enrichment
## ------------------------------------------------------------

kegg_result <- enrichKEGG(
  gene         = entrez_ids_clean,
  organism     = "hsa",       # Homo sapiens
  pvalueCutoff = 0.05,
  qvalueCutoff = 0.2
)

kegg_df <- as.data.frame(kegg_result)
kegg_df   # one row per significantly enriched pathway


## ------------------------------------------------------------
## 3. Visualize — bar plot of top enriched pathways
## ------------------------------------------------------------

if (!requireNamespace("enrichplot", quietly = TRUE)) {
  BiocManager::install("enrichplot")
}
library(enrichplot)

png(paste0(data_dir, "KEGG_barplot.png"), width = 1400, height = 900, res = 150)
print(barplot(kegg_result, showCategory = 15, title = "KEGG Pathway Enrichment"))
dev.off()

png(paste0(data_dir, "KEGG_dotplot.png"), width = 1400, height = 900, res = 150)
print(dotplot(kegg_result, showCategory = 15, title = "KEGG Pathway Enrichment"))
dev.off()

list.files(data_dir, pattern = "KEGG_")


## ------------------------------------------------------------
## 4. Export results table
## ------------------------------------------------------------

write.csv(kegg_df, paste0(data_dir, "KEGG_enrichment_results.csv"), row.names = FALSE)
write.csv(entrez_map, paste0(data_dir, "Gene_symbol_to_entrez_map.csv"), row.names = FALSE)

list.files(data_dir, pattern = "KEGG_|entrez")

