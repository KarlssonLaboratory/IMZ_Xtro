library(tidyverse)
library(biomaRt)
library(methylKit)

# Load data
mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")


# RNaseq
RNAseq <- readRDS("RNAseq/data/DGEList_filt_norm_IMZ_liver.rds")
RNAseq <- RNAseq[,RNAseq$samples$sex == "male"]
DE <- readRDS("RNAseq/data/DE_genes_list_male.rds")

# RRBS
RRBS <- readRDS("RRBS/data/myobj_united_not_normalized_male_cut_10_min_n_6_CpGs_tile_.rds")
meth_diff <- readRDS("RRBS/data/meth_diff_male_cut_10_min_n_6_CpGs_tile_.rds")
RRBS@sample.ids <- sub("_x", "", RRBS@sample.ids)
RRBS@sample.ids <- sub("_M_", "-M-", RRBS@sample.ids)
RRBS_ann <- readRDS("RRBS/data/annotated_df_male_cut_10_min_n_6_CpGs_tile_.rds") |>
  mutate(coord = paste0(seqnames, ":",start,"-",end))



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

RNAseq$genes <- RNAseq$genes |>
  left_join(gene_positions, by = join_by(GeneID == ensembl_gene_id))

RNAseq_tmm_log <- edgeR::cpm(RNAseq, log = T, prior.count = 1)

DE_sig <- DE |> dplyr::filter(adj.P.Val <= 0.05)

DE_sig_counts <- RNAseq_tmm_log[rownames(RNAseq_tmm_log) %in% rownames(DE_sig),]

################################################################################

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
RRBS <- RRBS |> 
  selectByOverlap(
    ranges = meth_diff |> 
      getMethylDiff(difference = 10, qvalue = 0.05) |> 
      GRanges() )
##
perc_meth_matrix <- percMethylation(RRBS)
rownames(perc_meth_matrix) <- paste0(RRBS$chr, ":", RRBS$start, "-", RRBS$end)



counts <- getData(RRBS)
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


###################################################

# bf_DEG <- readRDS("RNAseq/data/DE_genes_list_brain_female.rds")
# 
# mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")
# 
# gene_positions <- biomaRt::getBM(attributes = c("ensembl_gene_id",
#                                                 "chromosome_name", 
#                                                 'start_position', 
#                                                 "end_position", 
#                                                 "strand",
#                                                 "description"
# ),
# filters = 'ensembl_gene_id',
# values = bf_DEG$GeneID,
# uniqueRows = TRUE,
# mart = mart)
# 
# bf_DEG_ann <- bf_DEG |> 
#   filter(adj.P.Val <=0.05) |>
#   left_join(gene_positions, by = join_by(GeneID == ensembl_gene_id))
# 
# bf_meth <- readRDS("RRBS/data/annotated_df_brain.female_cut_10_min_n_5_CpGs_tile_.rds")

overlap_meth_DEG <- RRBS_ann |>
  left_join(DE_sig, by = join_by(feature == GeneID)) |>
  filter(!is.na(chromosome_name)) |>
  mutate("loc_cpg" = paste0(seqnames, ":", start, "-", end)) #|>
  # column_to_rownames("loc_cpg")


############

M_diff_meth_DEG <- M[rownames(M) %in% overlap_meth_DEG$loc_cpg,]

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

sig_corr <- correlation_results2 |> filter(qvalue <= 0.1)

detailed <- overlap_meth_DEG[overlap_meth_DEG$coord %in% sig_corr$locus,]


for (i in 1:nrow(sig_corr)) {
  locus <- sig_corr$locus[i]
  gene <- sig_corr$gene[i]
  symbol <- detailed$Symbol[i]
  
  group <- ifelse(grepl("Ctr", colnames(M_filtered_ordered)), "Control", "IMZ")
  
  
  
  p <- ggplot(data = data.frame(
    locus = M_filtered_ordered[locus,], 
    gene = DEG_counts_diffmeth_f_ordered[gene,],
    group = group
  ), aes(x = locus, y = gene, color = group)) +
    geom_point() +       # Scatter plot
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
