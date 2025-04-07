library(tidyverse)
library(biomaRt)
library(org.xenTro.eg.db)
library(methylKit)
library(clusterProfiler)
library(writexl)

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
filter_rows <- function(row) {
  # Count non-NA values in control group columns
  BEA1_non_na <- sum(!is.na(row[BEA1]))
  # Count non-NA values in treatment group columns
  BEA2_non_na <- sum(!is.na(row[BEA2]))
  
  NGI_non_na <- sum(!is.na(row[NGI]))
  
  # Check if there are at least 3 non-NA values in either group
  return(BEA1_non_na >= 2 & BEA2_non_na >= 2 & NGI_non_na >= 2)
}

# Apply the filter to all rows
valid_rows <- apply(M, 1, filter_rows)

# Count how many rows are invalid (do not meet the condition)
num_removed <- sum(!valid_rows)

# Subset the matrix to keep only the valid rows
M_filtered <- M[valid_rows, ]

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

# Print how many rows were removed
cat(num_removed, "rows were removed from the matrix because had less than 3 values per group.\n")


corr2 <- c_net_calculate_hmisc(t(M_filtered), 
                               t(DE_sig_counts), 
                               method = "spearman", 
                               p.adjust.method = "BH",
                               p.adjust.mode = "all"
)

saveRDS(corr2, file = paste0("integration/",group,"_correlations_cpgs_degs.rds"))


co_net2 <- c_net_build(corr2, 
                       p_threshold = 0.05, 
                       r_threshold = 0.8, 
                       use_p_adj = TRUE,
                       delete_single = T
)

V(co_net2)

vtx <- get_v(co_net2)

edg <- get_e(co_net2)
get_e(co_net2) |> head()


plot(co_net2)

most_repeated_values <- sort(table(edg$from), decreasing = TRUE)

###############################################################################

ov_key_cpg_directional <- function(cpg_list, diff_expression_direction) {
  
  ov_key_cpg <- list()
  
  
  for (i in names(cpg_list)) {
    
    ov_key_cpg[[i]] <- list()  
    
    most_corr <- edg |> filter(from == names(cpg_list[i]))
    
    
    ov_key_cpg[[i]]$cpg <- RRBS_ann[RRBS_ann$coord %in% names(cpg_list[i]),]
    
    # ov_key_cpg[[i]]$cpg <- names(cpg_list[i])
    
    
    
    check_genes <- DE_sig[DE_sig$GeneID %in% most_corr$to,]
    
    check_genes$direction <- ifelse(check_genes$logFC > 0, "up", "down")
    
    check_genes <- check_genes |> dplyr::filter(direction == diff_expression_direction)
    
    ov_key_cpg[[i]]$genes <- check_genes
    
    ov_key_cpg[[i]]$correlation <- most_corr |> dplyr::filter(to %in% check_genes$GeneID)
    
    mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")
    
    go_overrep <- enrichGO(gene          = check_genes$GeneID,
                           OrgDb         = org.xenTro.eg.db,
                           keyType = "ENSEMBL",
                           ont           = "ALL",
                           pAdjustMethod = "BH",
                           pvalueCutoff = 1,
                           qvalueCutoff = 0.05,
                           readable      = TRUE,
                           minGSSize = 10,
                           maxGSSize = 500)
    
    if (!is.null(go_overrep)) {
      go_ov_r <- setReadable(go_overrep, OrgDb = org.xenTro.eg.db, keyType = "ENSEMBL")
      
      ov_key_cpg[[i]]$ov_go <- go_overrep
      
      ov_key_cpg[[i]]$ov_go_result_list <- go_overrep@result
    }
    
    ###########################
    
    convert_ensembl_to_ens_df <- function(ensembl_genes_df) {
      
      # Convert ENSEMBL ID to Entrez ID using clusterProfiler::bitr
      
      ens_to_entrez <- bitr(ensembl_genes_df$GeneID, "ENSEMBL", "ENTREZID", org.xenTro.eg.db, drop = TRUE) %>%
        left_join(ensembl_genes_df, by = c("ENSEMBL" = "GeneID"))
      
      # Get gene names for Entrez IDs and join in the df
      
      entrez_names <- getBM(attributes = c("entrezgene_accession", 'entrezgene_id', "entrezgene_description"),
                            filters = 'entrezgene_id',
                            values = ens_to_entrez$ENTREZID,
                            uniqueRows = TRUE,
                            mart = mart) %>%
        distinct()
      
      entrez_names$entrezgene_id <- as.character(entrez_names$entrezgene_id)
      
      ens_to_entrez <- ens_to_entrez %>%
        left_join(entrez_names, by = c("ENTREZID" = "entrezgene_id"))
      
      return(ens_to_entrez)
    }
    
    sig_gene_entrez <- tryCatch({
      convert_ensembl_to_ens_df(check_genes)
    }, error = function(e) {
      message(paste("Skipping cpg:", i, "due to error in convert_ensembl_to_ens_df:", e$message))
      return(NULL) # Return NULL if an error occurs
    })
    
    
    kegg_overrep <- enrichKEGG(gene         = sig_gene_entrez$ENTREZID,
                               organism     = 'xtr',
                               qvalueCutoff = 0.05,
                               pAdjustMethod = "BH",
                               minGSSize = 10,
                               maxGSSize = 500,
                               use_internal_data = FALSE)
    
    if (!is.null(kegg_overrep)) {
      kegg_overrep <- kegg_overrep |>
        setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID") |>
        dplyr::filter(Count > 2) |> 
        mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))
      
      ov_key_cpg[[i]]$ov_kegg_result_list <- kegg_overrep@result
      ov_key_cpg[[i]]$ov_kegg <- kegg_overrep
    }
    
    
    
    
    
    
  }
  
  return(ov_key_cpg)
}

top_cpgs <- most_repeated_values[1:10]

ov_result_upregulated <- ov_key_cpg_directional(top_cpgs, "up")
ov_result_downregulated <- ov_key_cpg_directional(top_cpgs, "down")

saveRDS(list(ov_result_upregulated, ov_result_downregulated), file = paste0("integration/",group,"_ORA_results_key_cpgs.rds"))

go_up <- lapply(ov_result_upregulated, function(i) i$ov_go)
go_down <- lapply(ov_result_downregulated, function(i) i$ov_go)
kegg_up <- lapply(ov_result_upregulated, function(i) i$ov_kegg)
kegg_down <- lapply(ov_result_downregulated, function(i) i$ov_kegg)



gene_overlap_down <- lapply(ov_result_downregulated, function(i) c(i$cpg$feature,i$cpg$external_gene_name, i$cpg$location))


plot_common_gsea_terms <- function (go_result_list, kegg_result_list, 
                                    title, 
                                    subtitle = NULL,
                                    min_n,
                                    min_count) {
  
  go_result_list <- Filter(Negate(is.null), go_result_list)
  
  go_result_list_filt <- map(go_result_list, function (i) {i@result |> dplyr::filter(Count >= min_count)})
  
  # Extract the Description (terms) from each result
  terms_list <- lapply(go_result_list_filt, function(i) i$Description)
  
  # Flatten the list into a single vector of all terms
  all_terms <- unlist(terms_list)
  
  # Count the occurrences of each term across all lists
  term_counts <- table(all_terms)
  
  # Filter terms that appear in at least 3 lists
  common_factors <- names(term_counts[term_counts >= min_n]) # minimum number of CpGs showing each term
  
  annotated_data <- go_result_list_filt
  for (name in names(annotated_data)) {
    # Check if result has zero rows
    if (nrow(annotated_data[[name]]) > 0) {
      annotated_data[[name]]$locus <- factor(gsub(":(\\d+)-\\1$", ":\\1", name))
    } else {
      # If there are no rows, add a group column with zero elements
      annotated_data[[name]]$locus <- factor(rep(0, 0))  # Zero-length factor
    }
  }
  
  combined_data <- bind_rows(
    lapply(annotated_data, function (i) {i})
  )
  
  combined_data$Description <- factor(combined_data$Description, 
                                      levels = c(setdiff(unique(combined_data$Description), common_factors), common_factors))
  
  only_common_go <- combined_data |> dplyr::filter(Description %in% common_factors)
  
  
  # KEGG
  ##########################
  kegg_result_list <- Filter(Negate(is.null), kegg_result_list)
  
  kegg_result_list_filt <- map(kegg_result_list, function (i) {i@result |> dplyr::filter(Count >= min_count)})
  

  # Extract the Description (terms) from each result
  terms_list_kegg <- lapply(kegg_result_list_filt, function(i) i$Description)
  
  # Flatten the list into a single vector of all terms
  all_terms_kegg <- unlist(terms_list_kegg)
  
  # Count the occurrences of each term across all lists
  term_counts_kegg <- table(all_terms_kegg)
  
  # Filter terms that appear in at least 3 lists
  common_factors_kegg <- names(term_counts_kegg[term_counts_kegg >= min_n]) # minimum number of CpGs showing each term
  
  annotated_data_kegg <- kegg_result_list_filt
  for (name in names(annotated_data_kegg)) {
    # Check if result has zero rows
    if (nrow(annotated_data_kegg[[name]]) > 0) {
      annotated_data_kegg[[name]]$locus <- factor(gsub(":(\\d+)-\\1$", ":\\1", name))
      annotated_data_kegg[[name]]$ONTOLOGY <- "KEGG"
    } else {
      # If there are no rows, add a group column with zero elements
      annotated_data_kegg[[name]]$locus <- factor(rep(0, 0))  # Zero-length factor
      
    }
  }
  
  combined_data_kegg <- bind_rows(
    lapply(annotated_data_kegg, function (i) {i})
  )
  
  combined_data_kegg$Description <- factor(combined_data_kegg$Description, 
                                           levels = c(setdiff(unique(combined_data_kegg$Description), common_factors_kegg), common_factors_kegg))
  
  only_common_kegg <- combined_data_kegg |> dplyr::filter(Description %in% common_factors_kegg)
  
  
  
  # Plot
  
  go_kegg <- bind_rows(only_common_go, only_common_kegg)
  
  go_kegg$ONTOLOGY <- factor(go_kegg$ONTOLOGY, levels = c("BP", "MF", "CC", "KEGG"))
  
  go_kegg <- go_kegg %>%
    mutate(Description = str_wrap(Description, width = 25)) # Adjust the width as needed
  
  go_kegg$locus <- factor(
    go_kegg$locus,
    levels = unique(go_kegg$locus[order(
      as.numeric(str_extract(go_kegg$locus, "\\d+")), # Extract chromosome number
      as.numeric(str_extract(go_kegg$locus, "(?<=:)\\d+")) # Extract position after colon
    )]
    ))
  
  all_locus <- factor(gsub(":(\\d+)-\\1$", ":\\1", names(top_cpgs)))
  all_locus <- all_locus[order(
    as.numeric(str_extract(all_locus, "\\d+")), # Extract chromosome number
    as.numeric(str_extract(all_locus, "(?<=:)\\d+")) # Extract position after colon
  )]
  locus_colors <- setNames(scales::hue_pal()(length(all_locus)), all_locus)
  
  
  # plot_common <- ggplot(go_kegg, aes(x = Count, y = Description)) +
  #   geom_bar(stat="identity", width=0.6, position = position_dodge(preserve = "single"), aes(fill=locus)) +
  #   labs(title = paste0(title, " \nGene Over-representation Analysis")) +
  #   theme(axis.text.x = element_text(angle = 60, hjust = 1)) +
  #   facet_grid(ONTOLOGY ~ ., scales = "free", space = "free") +
  #   ylab(NULL)
  
  plot_common <- ggplot(go_kegg, aes(x = Description, y = Count)) +
    geom_bar(stat="identity", width=0.8, 
             position = position_dodge2(padding = 0.2, preserve = "single"), 
             aes(fill = locus)) +
    labs(title = paste0(title), subtitle = subtitle) +
    scale_fill_manual(values = locus_colors) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    facet_grid(. ~ ONTOLOGY, scales = "free", space = "free") +
    xlab(NULL)
  
  return(plot_common)
  
}


source("figures/ggsave_all_formats.R")

male_up_topcpgs_ov <- plot_common_gsea_terms(go_up, kegg_up, 
                                             title = "Liver Male",
                                             subtitle = "Gene Set Over-representation Analysis \nUpregulated genes correlated with key CpGs methylation levels",
                                             min_n = 2,
                                             min_count = 1)
male_up_topcpgs_ov

male_down_topcpgs_ov <- plot_common_gsea_terms(go_down, kegg_down, 
                                               title = "Liver Male", 
                                               subtitle = "Gene Set Over-representation Analysis \nDownregulated genes correlated with key CpGs methylation levels",
                                               min_n =  4,
                                               min_count = 5)

male_down_topcpgs_ov


saveRDS(list(male_up_topcpgs_ov, male_down_topcpgs_ov), file = paste0("integration/",group,"_ORAplots_key_cpgs.rds"))


ggsave_all_formats(
  plot = male_down_topcpgs_ov,
  filename = paste0("figures/",group,"_down_topcpgs_ov"),
  scale = 0.8,
  width = 50,
  height = 15,
  units = "cm",
  dpi = 300,
  bg = "white"
)

ggsave_all_formats(
  plot = male_up_topcpgs_ov,
  filename = paste0("figures/",group,"_up_topcpgs_ov"),
  scale = 0.8,
  width = 50,
  height = 15,
  units = "cm",
  dpi = 300,
  bg = "white"
)


split_genes <- strsplit(male_down_topcpgs_ov$data$geneID, "/")

# Flatten the list into a single vector
all_genes <- unlist(split_genes)

# Remove duplicates if desired
unique_genes <- unique(all_genes)
library(org.xenTro.eg.db)


unique_ens <- bitr(unique_genes, fromType = "SYMBOL", toType = "ENSEMBL", OrgDb = org.xenTro.eg.db)

saveRDS(unique_ens, paste0("integration/",group,"unique_ens.rds"))

unique_ens$ENSEMBL |> head()

##########################

# Network plot with only key CpGs

library(tidyverse)
library(ggplotify)

# genes_list <- purrr::map(c(ov_result_downregulated, ov_result_upregulated), function (x) {x[["genes"]][["GeneID"]]}) |> unlist() |> unique()

# Here I am gonna show only the downregulated, because its the one that there was significant enrichment

genes_list <- purrr::map(c(ov_result_downregulated), function (x) {x[["genes"]][["GeneID"]]}) |> unlist() |> unique()


corr3 <- purrr::map(corr2, function (x) {x[c(rownames(x) %in% names(top_cpgs)), c(colnames(x) %in% genes_list)]})

class(corr3) <- "corr"

co_net3 <- c_net_build(corr3, 
                       p_threshold = 0.05, 
                       r_threshold = 0.8, 
                       use_p_adj = TRUE,
                       delete_single = T
)

saveRDS(corr3, file = paste0("integration/",group,"_correlations_downregulated_finalplot_cpgs_degs.rds"))
saveRDS(co_net3, file = paste0("integration/",group,"_conet3_downregulated_finalplot_cpgs_degs.rds"))

plot(co_net3)

vertices <- get_v(co_net3)

vertices[vertices$type == FALSE,]$label <- gsub(":(\\d+)-\\1$", ":\\1", vertices[vertices$type == FALSE,]$label)

transcript_ids <- read.csv("./RNAseq/data/salmon_tx2gene.tsv", header = FALSE, sep = "\t")
colnames(transcript_ids) <- c("TXNAME", "GENEID", "GENENAME")

ens_symbol <- transcript_ids %>%
  dplyr::select(GENEID, GENENAME) %>%
  distinct(GENEID, .keep_all = TRUE)

# Match ensembl geneIDs with gene names from the tx2gene file output of nf-core/RNAseq
match_indices <- match(vertices[vertices$type == TRUE,]$name, ens_symbol$GENEID)

# Annotate the DGEList with gene names/symbols
vertices[vertices$type == TRUE,]$label <- ens_symbol$GENENAME[match_indices]
vertices[vertices$type == TRUE,]$label <- NA

vertices[vertices$type == TRUE,]$size <- 1.5

vertices[vertices$type == TRUE,]$v_class <- "Genes"
vertices[vertices$type == FALSE,]$v_class <- "CpGs"

vertices$label2 <- vertices$label

# Step 2: Update label2 with the SYMBOL from unique_ens where name matches ENSEMBL
# Create a named vector for mapping ENSEMBL to SYMBOL
ensembl_to_symbol <- setNames(unique_ens$SYMBOL, unique_ens$ENSEMBL)

# Update label2 regardless of its current value
vertices$label2 <- ifelse(vertices$name %in% names(ensembl_to_symbol),
                          ensembl_to_symbol[vertices$name],
                          vertices$label2)

rm_patterns <- grep("LOC|XB", vertices$label2)

vertices$label2[rm_patterns] <- NA

vertices[vertices$type == TRUE,]$color <- "gray35"
vertices[vertices$type == FALSE,]$color <- "black"

vertices$label_cex <- 1
vertices[vertices$type == TRUE,]$label_cex <- 0.8
vertices[vertices$type == FALSE,]$label_cex <- 1

vertices$label_font <- 1
vertices[vertices$type == TRUE,]$label_font <- 3
vertices[vertices$type == FALSE,]$label_font <- 2

V(co_net3)$v_class <- vertices$v_class

edges <- get_e(co_net3)
edges$lty <- 2

coors <- c_net_layout(co_net3, method = nicely())

# coors <- c_net_layout(co_net3, method = "circlepack")
coors <- c_net_layout(co_net3, method = "stress")

plotfun <- function () {
  
  c_net_plot(co_net3,
             coors = coors,
             main = "Correlation Network",
             sub = "",
             labels_num = "all", 
             # vertex.label.family = "arial",
             vertex.frame.color = "white",
             vertex.label.cex = vertices$label_cex,
             vertex.label.font = vertices$label_font,
             vertex.label.dist = 1,
             vertex.label = vertices$label2,
             vertex.color = c(Genes ="gray60",CpGs = "#00FFFF"), 
             vertex.size = vertices$size, 
             vertex.label.color = vertices$color,
             edge_width_range = c(0.5, 1.5), 
             edge.color = c(positive = "#99FF99", negative = "#FF9999"), 
             edge.curved = 0,
             edge.lty = 1,
             legend = T, 
             legend_number = T,  
             legend_cex = 1.5,
             legend_position = c(left_leg_x = -2, left_leg_y = 1, right_leg_x = 1.2, right_leg_y =
                                   1),
             group_legend_order = c("CpG Methylation", "Gene Expression"),
             group_legend_title = c("CpG Methylation", "Gene Expression"),
             edge_legend_title = "Correlation", 
             edge_legend_order = c("positive", "negative"),
             width_legend = T,
             # size_legend = T, size_legend_title = "Abundance",
             # lty_legend = T, lty_legend_title = "Omics relationship",
             width_legend_title = "Spearman's ρ"
             
  )
}

plotfun()

library(gridGraphics)
library(ggplotify)

# Capture the base R plot
grid.echo(plotfun)  # This converts the base R plot to a grid object

ggplot_network_down <- as.ggplot(grid.grab())

# Display the ggplot object
print(ggplot_network_down)

saveRDS(ggplot_network_down, file = paste0("integration/",group,"_ggplot_metanet.rds"))

png(paste0("figures/igraph_plot_",group,".png"), width = 10000, height = 6000, res = 600)

# Plot the graph
plotfun()


# Close the device
dev.off()

# Save as SVG

svg(paste0("figures/igraph_plot_",group,".svg"), width = 15, height = 9)

plotfun()  # Plot the graph

dev.off()  # Close the device



library(tidyverse)



cpgs_ngenes_down <- map(ov_result_downregulated, function (x) {
  
  x[["genes"]] |> nrow() 
  
}) |> unlist() |> as.data.frame() |> 
  
  rownames_to_column(var = "coord")



colnames(cpgs_ngenes_down)[2] <- "ngenes"





cpgs_locations_down <- map(ov_result_downregulated, function (x) {
  
  x[["cpg"]]
  
}) |> bind_rows() #|> left_join(cpgs_ngenes_down, by = "coord")





cpgs_locations_down <- cpgs_locations_down |>
  
  mutate(
    
    seqnames = factor(seqnames, levels = str_sort(unique(seqnames), numeric = TRUE)),
    
    description = str_remove(description, "\\[Source:Xenbase;Acc:XB-GENE-\\d+\\]"),
    
    mcols.meth.diff = round(mcols.meth.diff, 1),  # Round to 1 decimal place
    
    start = format(start, scientific = FALSE) %>% as.numeric(), # Keep integers without scientific notation
    
    Locus = paste0(seqnames, ":",start)
    
  ) |>
  
  dplyr::arrange(seqnames, start) |>
  
  dplyr::select(Locus, mcols.meth.diff, feature, external_gene_name, description, location) |>
  
  S4Vectors::rename(
    
    mcols.meth.diff = "Methylation Difference (%)",
    
    feature = "Ensembl gene name",
    
    external_gene_name = "Symbol",
    
    description = "Description",
    
    location = "Location"
    
  ) |>
  
  mutate(across(everything(), ~ ifelse(is.na(.) | . == "", "--", .)))



write_xlsx(cpgs_locations_down, path = paste0("integration/tables/",group,"_key_cpgs_locations_down.xlsx"), col_names = TRUE, format_headers = TRUE)



clipr::write_clip(cpgs_locations_down)





#############################################



create_excel_ORA_key_CpGs <- function(ov_result_list, file_name) {
  
  
  
  list_ov_result <- map(ov_result_list, function (x) {
    
    ov <- if (!is.null(x[["ov_go"]])) {
      x[["ov_go"]]@result
    } else {
      data.frame()
    }
    
    kegg <- if (!is.null(x[["ov_kegg"]])) {
      x[["ov_kegg"]]@result
    } else {
      data.frame()
    }
    
    list_ov_result <- ov |>
      bind_rows(ov,kegg)
    
    return(list_ov_result)
  })
  
  
  
  ovr_names_modified <- sub("-.*", "", names(list_ov_result))     # Remove everything after the first '-'
  
  ovr_names_modified <- sub(":", "-", ovr_names_modified) # Replace ':' with '-'
  
  
  
  names(list_ov_result) <- ovr_names_modified
  
  
  
  write_xlsx(list_ov_result, path = paste0("integration/tables/", file_name), col_names = TRUE, format_headers = TRUE)
  
}



create_excel_ORA_key_CpGs(ov_result_downregulated, paste0(group,"_ORA_key_CpGs_DOWNregulated.xlsx"))



create_excel_ORA_key_CpGs(ov_result_upregulated, paste0(group,"_ORA_key_CpGs_UPregulated.xlsx"))


match_indices <- match(edg$to, ens_symbol$GENEID)


# Annotate the DGEList with gene names/symbols

edg$Symbol <- ens_symbol$GENENAME[match_indices]



edges_table <- edg |>
  
  dplyr::select(from, to, Symbol, cor, p.value, p.adjust) |> 
  
  mutate(across(cor, ~ round(.x, digits = 2))) |>
  
  mutate(across(c(p.value, p.adjust), ~ if_else(.x < 0.001,
                                                
                                                format(.x, scientific = TRUE, digits = 3),
                                                
                                                format(round(.x, digits = 3), nsmall = 3)
                                                
  ))) |>
  
  dplyr::rename("gene" = to,
                
                "CpG" = from,
                
                "spearman's ρ" = cor,
                
                "gene symbol" = Symbol
                
  )



library(writexl)



write_xlsx(edges_table, path = "integration/tables/male_correlations_DMC.DEG.xlsx", col_names = TRUE, format_headers = TRUE)



length(unique(edges_table$gene))

length(unique(edges_table$CpG))

