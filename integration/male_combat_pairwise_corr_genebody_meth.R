library(tidyverse)
library(biomaRt)
library(methylKit)

group <- "male"

# Load data
mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")


# RNaseq
RNAseq <- readRDS("RNAseq/data/DGEList_filt_norm_IMZ_liver.rds")
RNAseq <- RNAseq[,RNAseq$samples$sex == group]
DE <- readRDS(paste0("RNAseq/data/DE_genes_list_", group,".rds"))

gene_positions <- getBM(attributes = c("ensembl_gene_id",
                                       "chromosome_name", 
                                       'start_position', 
                                       "end_position", 
                                       "strand",
                                       "description"
),
filters = 'ensembl_gene_id',
values = RNAseq$genes$GeneID,
uniqueRows = TRUE,
mart = mart)

RNAseq$genes <- RNAseq$genes %>%
  left_join(gene_positions, by = join_by(GeneID == ensembl_gene_id))

RNAseq_tmm_log <- edgeR::cpm(RNAseq, log = T, prior.count = 1)

DE_sig <- DE |> dplyr::filter(adj.P.Val <= 0.05)

DE_sig_counts <- RNAseq_tmm_log[rownames(RNAseq_tmm_log) %in% rownames(DE_sig),]


# RRBS
RRBS <- readRDS(paste0("RRBS/data/myobj_united_not_normalized_",group ,"_cut_10_min_n_6_CpGs_tile_.rds"))
meth_diff <- readRDS(paste0("RRBS/data/meth_diff_",group,"_cut_10_min_n_6_CpGs_tile_.rds"))
RRBS@sample.ids <- sub("_x", "", RRBS@sample.ids)
# RRBS@sample.ids <- sub("_M_", "-M-", RRBS@sample.ids)
RRBS_ann <- readRDS(paste0("RRBS/data/annotated_df_",group,"_cut_10_min_n_6_CpGs_tile_.rds")) |>
  mutate(coord = paste0(seqnames, ":",start,"-",end))

meth_cut <- 10
qvalue_cut <- 0.05
meth_diff_sig <- getMethylDiff(meth_diff,
                               difference = meth_cut,
                               qvalue = qvalue_cut)

perc_meth_matrix <- percMethylation(RRBS)

# calculate standard deviation of CpGs
sdev_meth <- matrixStats::rowSds(perc_meth_matrix, na.rm = TRUE)
# hist(sdev_meth, breaks = 100)
RRBS <- RRBS[sdev_meth > 2]

RRBS <- RRBS[!grepl("Sca", RRBS$chr), ] #remove CpG located in scaffolds, to smooth further analysis
##
# RRBS <- RRBS |>
#   selectByOverlap(
#     ranges = meth_diff |>
#       getMethylDiff(difference = 10, qvalue = 0.05) |>
#       GRanges() )
#
perc_meth_matrix <- percMethylation(RRBS)
rownames(perc_meth_matrix) <- paste0(RRBS$chr, ":", RRBS$start, "-", RRBS$end)



counts <- methylKit::getData(RRBS)
rownames(counts) <- paste0(RRBS$chr, ":", RRBS$start, "-", RRBS$end)


# Assuming your matrix is named 'mat'
n <- ncol(counts)  # Number of columns in the matrix

# Generate sequences for the start and end of each pair
Me <- seq(6, n, by = 3)
Un <- seq(7, n, by = 3)

# Subset the matrix with the generated sequence
UnMethylated <- as.matrix(counts[, Un])
Methylated <- as.matrix(counts[, Me])

M <- log2(Methylated + 2) - log2(UnMethylated + 2)
colnames(M) <- RRBS@sample.ids





# Define the list containing the bismark coverage files.
file_path <- list.files("RRBS/methylation_coverage/", full.names = TRUE)
file_name <- list.files("RRBS/methylation_coverage/")
sample_name <- file_name %>% str_extract(".*\\d+_\\w+_\\w+") %>% str_remove("_1_val_1_bismark_bt2_pe")

# Sorting files
male_path <- file_path[grep("_M_", file_path)]
male_sample <- sample_name[grep("_M_", sample_name)]

female_path <- file_path[grep("_F_", file_path)]
female_sample <- sample_name[grep("_F_", sample_name)]

control_path <- file_path[grep("_Ctr", file_path)]
control_sample <- sample_name[grep("_Ctr", sample_name)]

imz_path <- file_path[grep("_Mid", file_path)]
imz_sample <- sample_name[grep("_Mid", sample_name)]

control_female_path <- file_path[grep("F_Ctr", file_path)]
control_female_sample <- sample_name[grep("F_Ctr", sample_name)]

control_male_path <- file_path[grep("M_Ctr", file_path)]
control_male_sample <- sample_name[grep("M_Ctr", sample_name)]

imz_male_path <- file_path[grep("M_Mid", file_path)]
imz_male_sample <- sample_name[grep("M_Mid", sample_name)]

imz_female_path <- file_path[grep("F_Mid", file_path)]
imz_female_sample <- sample_name[grep("F_Mid", sample_name)]

path <- c(control_male_path, imz_male_path, control_female_path, imz_female_path)
sample <- c(control_male_sample, imz_male_sample, control_female_sample, imz_female_sample)
batch <- ifelse(grepl("_x", sample), "NGI", "BEA")

treatment <- ifelse(grepl("_Mid", sample), "IMZ", "Ctr")
sex <- ifelse(grepl("_M_", sample), "M", "F")

targets <- data.frame(
  "path" = path,
  "sample" = sample, 
  "sex" = sex,
  "treatment" = treatment,
  "batch" = batch,
  "group" = paste(sex,treatment, sep ="_")
)

targets$treatment <- factor(targets$treatment, levels = c("Ctr", "IMZ"))

rownames(targets) <- targets$sample

targets[c("77_M_Mid","88_F_Mid","85_M_Ctr","76_F_Mid","32_M_Ctr","79_F_Ctr","25_F_Ctr","89_F_Ctr","73_M_Ctr","91_F_Mid","36_F_Mid"), "batch"] <- "BEA2"

# targets <- targets %>% dplyr::filter(batch != "NGI")

split <- split(targets, targets$sex)

targets$sample <- str_remove_all(string = targets$sample, pattern = "_x")

### Remove rows that don't have at least 3 non NA values after selecting only common samples
# Identify control and treatment group columns
BEA1 <- colnames(M)[colnames(M)%in% subset(targets, batch == "BEA")$sample]
BEA2 <- colnames(M)[colnames(M)%in% subset(targets, batch == "BEA2")$sample]
NGI <- colnames(M)[colnames(M)%in% subset(targets, batch == "NGI")$sample]

control_cols <- grepl("Ctr", colnames(M))
treatment_cols <- grepl("Mid", colnames(M))
# Function to check if a row meets the criteria
filter_rows_per_batch <- function(row) {
  # Count non-NA values in control group columns
  BEA1_non_na <- sum(!is.na(row[BEA1]))
  # Count non-NA values in treatment group columns
  BEA2_non_na <- sum(!is.na(row[BEA2]))
  
  NGI_non_na <- sum(!is.na(row[NGI]))
  
  # Check if there are at least 3 non-NA values in either group
  return(BEA1_non_na >= 2 & BEA2_non_na >= 2 & NGI_non_na >= 2)
}

# Apply the filter to all rows
valid_rows_batch <- apply(M, 1, filter_rows_per_batch)

# Count how many rows are invalid (do not meet the condition)
num_removed_batch <- sum(!valid_rows_batch)

# Subset the matrix to keep only the valid rows
M_filtered <- M[valid_rows_batch, ]

modcombat = model.matrix(~as.factor(split$M$treatment), data=split$M)

mod0 = model.matrix(~ 1, data=split$M)


batch = split$M$batch |> factor() |> as.numeric()
library(sva)

combat_M = ComBat(dat=M_filtered, batch=batch, mod=modcombat, par.prior=TRUE, prior.plots=TRUE)

pValuesComBat = f.pvalue(combat_M,modcombat,mod0)
qValuesComBat = p.adjust(pValuesComBat,method="BH")


RRBS_diff_meth <- RRBS |>
  selectByOverlap(
    ranges = meth_diff |>
      getMethylDiff(difference = 10, qvalue = 0.05) |>
      GRanges() )

counts_diff_meth <- methylKit::getData(RRBS_diff_meth)
rownames(counts_diff_meth) <- paste0(RRBS_diff_meth$chr, ":", RRBS_diff_meth$start, "-", RRBS_diff_meth$end)

combat_M_diff_meth <- combat_M[rownames(combat_M) %in% rownames(counts_diff_meth),]

library(MetaNet)

source("integration/MEtaNet_hmisc_correlation.R")

# Step 1: Identify common column names
colnames(combat_M_diff_meth) <- sub("_M_", "-M-", colnames(combat_M_diff_meth))

common_samples <- intersect(colnames(DE_sig_counts), colnames(combat_M_diff_meth))

# Step 2: Subset both datasets
DE_sig_counts_f <- DE_sig_counts[, common_samples, drop = FALSE]
M_f <- combat_M_diff_meth[, common_samples, drop = FALSE]

# Check the column names of the subsets
print(colnames(DE_sig_counts_f))
print(colnames(M_f))

# Step 1: Count the number of samples in each dataset before subsetting
num_samples_RNAseq_filt_before <- ncol(DE_sig_counts)
num_samples_M_before <- ncol(M)

# Step 2: Count the number of samples after subsetting
num_samples_RNAseq_filt_after <- ncol(DE_sig_counts_f)
num_samples_M_after <- ncol(M_f)

# Step 3: Create a message
message <- paste(
  "Before subsetting:\n",
  "RNAseq_filt had", num_samples_RNAseq_filt_before, "samples.\n",
  "M had", num_samples_M_before, "samples.\n\n",
  "After subsetting:\n",
  "RNAseq_filt_subset has", num_samples_RNAseq_filt_after, "samples.\n",
  "M_subset has", num_samples_M_after, "samples."
)

# Print the message
message(message)


### Remove rows that don't have at least 3 non NA values after selecting only common samples
# Identify control and treatment group columns
control_cols <- grepl("Ctr", colnames(M_f))
treatment_cols <- grepl("Mid", colnames(M_f))

# Function to check if a row meets the criteria
filter_rows <- function(row) {
  # Count non-NA values in control group columns
  control_non_na <- sum(!is.na(row[control_cols]))
  # Count non-NA values in treatment group columns
  treatment_non_na <- sum(!is.na(row[treatment_cols]))
  
  # Check if there are at least 3 non-NA values in either group
  return(control_non_na >= 3 & treatment_non_na >= 3)
}

# Apply the filter to all rows
valid_rows <- apply(M_f, 1, filter_rows)

# Count how many rows are invalid (do not meet the condition)
num_removed <- sum(!valid_rows)

# Subset the matrix to keep only the valid rows
M_filtered <- M_f[valid_rows, ]

###################################################


overlap_meth_DEG <- RRBS_ann |>
  left_join(DE_sig, by = join_by(feature == GeneID)) |>
  filter(!is.na(chromosome_name)) |>
  mutate("loc_cpg" = paste0(seqnames, ":", start, "-", end)) #|>
# column_to_rownames("loc_cpg")

overlap_meth_DEG <- overlap_meth_DEG[overlap_meth_DEG$loc_cpg %in% rownames(M_filtered),]
############

M_diff_meth_DEG <- M_filtered[rownames(M_filtered) %in% overlap_meth_DEG$loc_cpg,]

DEG_counts_diffmeth <- DE_sig_counts[match(overlap_meth_DEG$feature, rownames(DE_sig_counts)), ]


common_samples <- intersect(colnames(DEG_counts_diffmeth), colnames(M_diff_meth_DEG))

# Step 2: Subset both datasets
DEG_counts_diffmeth_f <- DEG_counts_diffmeth[, common_samples, drop = FALSE]
M_f <- M_diff_meth_DEG[, common_samples, drop = FALSE]

# Check the column names of the subsets
print(colnames(DEG_counts_diffmeth_f))
print(colnames(M_f))

# Step 1: Count the number of samples in each dataset before subsetting
num_samples_RNAseq_filt_before <- ncol(DE_sig_counts)
num_samples_M_before <- ncol(M)

# Step 2: Count the number of samples after subsetting
num_samples_RNAseq_filt_after <- ncol(DEG_counts_diffmeth_f)
num_samples_M_after <- ncol(M_f)

# Step 3: Create a message
message <- paste(
  "Before subsetting:\n",
  "RNAseq_filt had", num_samples_RNAseq_filt_before, "samples.\n",
  "M had", num_samples_M_before, "samples.\n\n",
  "After subsetting:\n",
  "RNAseq_filt_subset has", num_samples_RNAseq_filt_after, "samples.\n",
  "M_subset has", num_samples_M_after, "samples."
)

# Print the message
message(message)


### Remove rows that don't have at least 3 non NA values after selecting only common samples
# Identify control and treatment group columns
control_cols <- grep("Ctr", colnames(M_f))
treatment_cols <- grep("Mid", colnames(M_f))

# Function to check if a row meets the criteria
filter_rows <- function(row) {
  # Count non-NA values in control group columns
  control_non_na <- sum(!is.na(row[control_cols]))
  # Count non-NA values in treatment group columns
  treatment_non_na <- sum(!is.na(row[treatment_cols]))
  
  # Check if there are at least 3 non-NA values in either group
  return(control_non_na >= 3 | treatment_non_na >= 3)
}

# Apply the filter to all rows
valid_rows <- apply(M_f, 1, filter_rows)

# Count how many rows are invalid (do not meet the condition)
num_removed <- sum(!valid_rows)

# Subset the matrix to keep only the valid rows
M_filtered <- M_f[valid_rows, ]

# Print how many rows were removed
cat(num_removed, "rows were removed from the matrix because had less than 3 values per group.\n")

M_filtered_ordered <- M_filtered[overlap_meth_DEG$loc_cpg, , drop = FALSE]

# Reorder DE_sig_counts_f to match the 'features' column of overlap_meth_DEG
DEG_counts_diffmeth_f_ordered <- DEG_counts_diffmeth_f[overlap_meth_DEG$feature, , drop = FALSE]

cor_coeffs <- c()
p_values <- c()


for (i in 1:nrow(M_filtered_ordered)) {
  # Use Hmisc::rcorr for Spearman correlation
  result <- Hmisc::rcorr(as.numeric(DEG_counts_diffmeth_f_ordered[i, ]), as.numeric(M_filtered_ordered[i, ]), type = "spearman")
  
  
  # Extract the correlation coefficient and p-value
  cor_coeffs[i] <- result$r[1, 2]  # Correlation coefficient
  p_values[i] <- result$P[1, 2]    # P-value
}

library(qvalue)

# Combine results into a data frame
correlation_results2 <- data.frame(
  gene = rownames(DEG_counts_diffmeth_f_ordered),
  locus = rownames(M_filtered_ordered),
  Spearman_Coefficient = cor_coeffs,
  P_Value = p_values,
  FDR = p.adjust(p_values, method = "BH"),
  qvalue = qvalue(p_values)$qvalues
)

# View the results
head(correlation_results2)

sig_corr <- correlation_results2 |> filter(FDR <= 0.1)

detailed <- overlap_meth_DEG[overlap_meth_DEG$coord %in% sig_corr$locus,]


for (i in 1:nrow(sig_corr)) {
  locus <- sig_corr$locus[i]
  gene <- sig_corr$gene[i]
  symbol <- detailed$Symbol[i]
  
  p <- ggplot(data = data.frame(
    locus = M_filtered_ordered[locus,], 
    gene = DEG_counts_diffmeth_f_ordered[gene,]
  ), aes(x = locus, y = gene)) +
    geom_point(color = "blue") +       # Scatter plot
    geom_smooth(method = "lm", se = TRUE, color = "red") + # Regression line
    labs(
      title = "Correlation Plot",
      x = locus,
      y = symbol
    ) +
    annotate("text", label = paste0("r = ", sig_corr$Spearman_Coefficient[i])) +
    theme_minimal()
  
  print(p)
}
