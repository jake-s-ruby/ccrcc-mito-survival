# Normalize on the full transcriptome, then subset to mitochondrial genes

# ==============================================================================
# mito_kirc_data_preprocess.R
#
# Project : Mitochondrial gene expression and overall survival in TCGA-KIRC
# Purpose : Convert raw UCSC Xena downloads into an analysis-ready
#           patient x mitochondrial-gene matrix plus a matched clinical table.
#
# Inputs  (data/raw/):
#   TCGA-KIRC.star_counts.tsv.gz   GDC expression, log2(count + 1)
#   TCGA-KIRC.survival.tsv.gz      OS, OS.time, _PATIENT
#   TCGA-KIRC.clinical.tsv.gz      stage, age, sex
#   Human.MitoCarta3.0.xls         Broad Institute mitochondrial inventory
#
# Outputs (data/processed/):
#   kirc_mito_vst.rds              patients x mitochondrial genes (VST)
#   kirc_clinical.rds              matched clinical + survival table
#   qc_metrics.rds                 QC numbers for the report (Q7)
# ==============================================================================

library(data.table)
library(DESeq2)
library(readxl)

RAW_DIR <- "data/raw"
OUT_DIR <- "data/processed"
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

qc <- list() 

# ------------------------------------------------------------------------------
# 1. Load expression and reverse log transform
# ------------------------------------------------------------------------------
# STAR output contains log2(count + 1) of the RAW counts

expr <- fread(file.path(RAW_DIR, "TCGA-KIRC.star_counts.tsv.gz"))

gene_ids <- expr[[1]]
mat <- as.matrix(expr[, -1])
rownames(mat) <- gene_ids
# rm(expr)

counts <- round(2^mat - 1)
storage.mode(counts) <- "integer"
# rm(mat)

qc$genes_input   <- nrow(counts)
qc$samples_input <- ncol(counts)

# Library size
libsize <- colSums(counts) / 1e6
hist(libsize, breaks = 40, xlab = "Library size (millions)",
     main = "Sequencing depth per sample")

# Genes detected per sample
detected <- colSums(counts > 0)
plot(libsize, detected, pch = 16, cex = 0.5,
     xlab = "Library size (M)", ylab = "Genes detected")

# Mean expression
plot(density(log2(rowMeans(counts) + 1)), main = "Per-gene mean expression",
     xlab = "log2(mean count + 1)")
abline(v = log2(10), col = "red", lty = 2)

# ------------------------------------------------------------------------------
# 2. Sample filtering
# ------------------------------------------------------------------------------
# TCGA barcode: TCGA-XX-YYYY-01A
#                              ^^ field 4, sample type code
#   01 = primary solid tumour
#   11 = solid tissue normal   <- must be excluded (no survival outcome)


bc          <- strsplit(colnames(counts), "-")
sample_type <- vapply(bc, function(x) substr(x[4], 1, 2), character(1))
patient     <- vapply(bc, function(x) paste(x[1:3], collapse = "-"), character(1))

qc$sample_type_table <- table(sample_type)

is_tumour <- sample_type == "01"
counts    <- counts[, is_tumour, drop = FALSE]
patient   <- patient[is_tumour]

# Some patients have multiple samples
# Keep one per patient so no individual is counted twice in the survival model.
dup     <- duplicated(patient)
counts  <- counts[, !dup, drop = FALSE]
colnames(counts) <- patient[!dup]

qc$samples_tumour <- sum(is_tumour)
qc$patients_kept  <- ncol(counts)


# ------------------------------------------------------------------------------
# 3. Low-expression gene filter
# ------------------------------------------------------------------------------
# Applied across the FULL transcriptome. Genes detected in only a handful of
# samples contribute noise and destabilise the variance-stabilising fit.
# Threshold: at least 10 counts in at least 25% of patients.

keep_gene <- rowSums(counts >= 10) >= (0.25 * ncol(counts))
counts    <- counts[keep_gene, ]

qc$genes_after_filter <- nrow(counts)


# ------------------------------------------------------------------------------
# 4. Variance-stabilising transform
# ------------------------------------------------------------------------------
# ---------------------
# Estimate size factors on full transcriptome

dds <- DESeqDataSetFromMatrix(
  countData = counts,
  colData   = data.frame(row.names = colnames(counts)),
  design    = ~ 1
)

dds <- estimateSizeFactors(dds)
qc$size_factor_range <- range(sizeFactors(dds))  

vsd      <- vst(dds, blind = TRUE)
expr_vst <- assay(vsd)


# ------------------------------------------------------------------------------
# 5. Join to MitoCarta 3.0
# ------------------------------------------------------------------------------
# EnsemblIDs have version suffixes (ENSG00000000003.15).
# MitoCarta does not. I will strip the suffix on both sides before merging.

rownames(expr_vst) <- sub("\\..*$", "", rownames(expr_vst))

# Read in MitoCarta 3.0
mito <- read_excel(file.path(RAW_DIR, "Human.MitoCarta3.0.xls"),
                   sheet = "A Human MitoCarta3.0") |> 
  setDT()

# One row per Ensembl ID 
mito_map <- mito[, .(ensembl = trimws(unlist(strsplit(
                        `EnsemblGeneID_mapping_version_20200130`, "\\|")))),
                 by = .(symbol  = Symbol,
                        pathway = `MitoCarta3.0_MitoPathways`,
                        subloc  = `MitoCarta3.0_SubMitoLocalization`)]

# Remove duplicates and NAs
mito_map <- mito_map[!is.na(ensembl) & ensembl != "NA"]
mito_map <- unique(mito_map, by = "ensembl")

matched  <- intersect(rownames(expr_vst), mito_map$ensembl)
qc$mitocarta_total   <- nrow(mito_map)
qc$mitocarta_matched <- length(matched)

mito_expr <- t(expr_vst[matched, ])          # transpose: patients x genes
mito_map  <- mito_map[match(matched, ensembl)]

# 13 mtDNA-encoded genes (MT-*) likely exhibit extreme expression levels 
qc$mtdna_encoded <- grep("^MT-", mito_map$symbol, value = TRUE)


# ------------------------------------------------------------------------------
# 6. Clinical and survival
# ------------------------------------------------------------------------------

# Read in survival data and 
surv <- fread(file.path(RAW_DIR, "TCGA-KIRC.survival.tsv.gz"))
clin <- fread(file.path(RAW_DIR, "TCGA-KIRC.clinical.tsv.gz"))

surv <- surv[substr(sample, 14, 15) == "01"]
surv <- unique(surv, by = "_PATIENT")

clin <- clin[substr(sample, 14, 15) == "01"]
clin <- unique(clin, by = "submitter_id")

clin_slim <- clin[, .(
  patient = submitter_id,
  stage   = `ajcc_pathologic_stage.diagnoses`,
  age     = `age_at_earliest_diagnosis_in_years.diagnoses.xena_derived`,
  sex     = `gender.demographic`
)]

pheno <- merge(
  surv[, .(patient = `_PATIENT`, OS, OS.time)],
  clin_slim, by = "patient"
)

# NOTE: tumour_grade is "Not Reported" for every KIRC patient 
# Fuhrman grade is unavailable here. Stage alone is used as the
# clinical adjustment set; this is recorded as a limitation (Q12).

pheno <- pheno[!is.na(stage) & !is.na(age) & !is.na(sex) & OS.time > 0]
pheno[, stage := factor(stage, levels = c("Stage I","Stage II","Stage III","Stage IV"))]
pheno[, sex   := factor(sex)]

# Align expression and clinical to the same patients, in the same order.
common    <- intersect(rownames(mito_expr), pheno$patient)
mito_expr <- mito_expr[common, ]
pheno     <- pheno[match(common, patient)]
# identical(rownames(mito_expr), pheno$patient)

qc$final_n      <- nrow(pheno)
qc$final_events <- sum(pheno$OS == 1)
qc$final_genes  <- ncol(mito_expr)


# ------------------------------------------------------------------------------
# 7. Save
# ------------------------------------------------------------------------------

saveRDS(mito_expr, file.path(OUT_DIR, "kirc_mito_vst.rds"))
saveRDS(pheno,     file.path(OUT_DIR, "kirc_clinical.rds"))
saveRDS(mito_map,  file.path(OUT_DIR, "kirc_mito_annotation.rds"))
saveRDS(qc,        file.path(OUT_DIR, "qc_metrics.rds"))
