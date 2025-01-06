if (!require("writexl")) {
  install.packages("writexl")
}

if (!require("tidyverse")) {
  install.packages("tidyverse")
}

if (!require("tximport")) {
  BiocManager::install("tximport")
}

if (!require("edgeR")) {
  BiocManager::install("edgeR")
}


if (!require("writexl")) {
  install.packages("writexl")
}

if (!require("tidyverse")) {
  install.packages("tidyverse")
}

if (!require("tximport")) {
  BiocManager::install("tximport")
}

if (!require("edgeR")) {
  BiocManager::install("edgeR")
}


# Read folders and file names from the output of Salmon (one folder per sample, with quant.sf inside each folder)
folders <- list.dirs("./RNAseq/data/quant/", full.names = TRUE, recursive = FALSE)
sample_id <- list.dirs("./RNAseq/data/quant/", full.names = FALSE, recursive = FALSE)

files <- file.path(folders, "quant.sf")
names(files) <- sample_id

# Create dataframe with the file paths and merge with metadata

df_files <- data.frame(folders, sample_id, files) %>% 
  mutate(tissue =  "liver",
         sex = case_when(grepl("M-", sample_id) ~ "male",
                         grepl("F-", sample_id) ~ "female"),
         treatment = case_when(grepl("-Ctr", sample_id) ~ "control",
                               grepl("-Mid", sample_id) ~ "imz")
  )
rownames(df_files) <- df_files$sample_id


# Order files according to tissue treatment and sex
df_files <- df_files[order(df_files$tissue),]
df_files <- df_files[order(df_files$treatment),]
df_files <- df_files[order(df_files$sex),]

# Transform variables to factors
df_files$tissue <- factor(df_files$tissue)
df_files$sex <- factor(df_files$sex)
df_files$treatment <- factor(df_files$treatment)



####################################################################################

# Filter Tissue and sex for analysis
df_files <- df_files %>%
  mutate(group = paste0(sex, "_", treatment),
         animal_ID = factor(str_extract(sample_id, "\\d+"))
  )

# df_files <- df_files  |>
#   dplyr::filter(!animal_ID %in% c("21" # liver samples, excluded due to low similarity with other samples
# 
#   ))

# df_files <- df_files  |>
#   dplyr::filter(sex == "female"
#                                   
#   )


# Read transcript to gene table from Salmon
transcript_ids <- read.csv("./RNAseq/data/salmon_tx2gene.tsv", header = FALSE, sep = "\t")
colnames(transcript_ids) <- c("TXNAME", "GENEID", "GENENAME")

# Import quant.sf files
txi <- tximport(df_files$files, type = "salmon", tx2gene = transcript_ids)

# Select only genes rather than transcripts, and keep unique values for later adding gene names/symbols
ens_symbol <- transcript_ids %>%
  dplyr::select(GENEID, GENENAME) %>%
  distinct(GENEID, .keep_all = TRUE)

# Create a list with ensembl geneIDs based on the txi
geneID <- list(GeneID = rownames(txi$counts))

# Create a DGEList object for edgeR Differential Gene Expression analysis
y <- DGEList(counts = txi$counts, 
             genes = geneID, 
             samples = df_files[,c("sample_id", "tissue", "sex", "treatment", "group")]
)
y$samples

colnames(y$counts) <- y$samples$sample_id
# Annotation
# Match ensembl geneIDs with gene names from the tx2gene file output of nf-core/RNAseq
match_indices <- match(y$genes$GeneID, ens_symbol$GENEID)

# Annotate the DGEList with gene names/symbols
y$genes$Symbol <- ens_symbol$GENENAME[match_indices]

# Order counts by the sum of counts in all samples, with most expressed on top
o <- order(rowSums(y$counts), decreasing=TRUE)
y <- y[o,]

# Save unfiltered count DGEList
rds_filename <- paste0("IMZ_liver.rds")
saveRDS(y, file = paste0("./RNAseq/data/DGEList_unfiltered_", rds_filename))


# Construct model design matrix
design <- model.matrix(~ 0 + group , data = df_files)



# Filtering and Normalization
# Filter by expression levels:
keep <- filterByExpr(y, 
                     min.count = 10, # minimum count in some samples to keep the genes in the analysis
                     min.total.count = 15,
                     group = y$samples$group,
                     design = design,
                     large.n = 10, # n of samples per group to be considered large
                     min.prop = 0.7 # in large samples, the minimum proportion of samples that the gene needs to be expressed in
)
summary(keep)

y <- y[keep, , keep.lib.sizes=FALSE]

# Normalize Library Sizes
y <- normLibSizes(y,
                  method = "TMM"
)
y$samples

# Save filtered normalized counts
saveRDS(y, file = paste0("./RNAseq/data/DGEList_filt_norm_", rds_filename))


# Data exploration with MDS
plotMDS(y, col=c(1:4)[y$samples$group])

# Estimate Negative Binomial dispersion
y <- estimateDisp(y, design, robust=TRUE)
y$common.dispersion
plotBCV(y) # visualize dispersion

# Make a contrasts matrix for pairwise comparisons in more complex model designs
contr <- makeContrasts(female = groupfemale_imz-groupfemale_control,
                       male = groupmale_imz-groupmale_control,
                       # mVSf = (groupmale_imz+groupmale_control)/2-(groupfemale_imz+groupfemale_control)/2,
                       # ctrVSimz = (groupmale_imz+groupfemale_imz)/2-(groupmale_control+groupfemale_control)/2,
                       interaction_F.M = (groupfemale_imz-groupfemale_control) - (groupmale_imz-groupmale_control),
                       levels = design)

fit <- glmFit(y, design)
saveRDS(fit, file = paste0("./RNAseq/data/DGEGLMfit_", rds_filename))


# Conduct likelihood ratio tests
# lrt <- glmLRT(fit,
#               # contrast = contr[,"Fem"] # set contrasts in more complex designs
#               )

lrt_pipeline <- function(contrast) {
  
  lrt <- glmLRT(fit,
                contrast = contr[,contrast] # set contrasts in more complex designs
  )
  
  assign(paste0("lrt_" ,contrast), lrt, envir = .GlobalEnv)
  
  rds_filename_contr <- paste0("IMZ_", contrast,".rds")
  
  saveRDS(lrt, 
          file = paste0("./RNAseq/data/DE_genes_LRT_", rds_filename_contr))
  
  DE_genes_list <- topTags(lrt, n = Inf)
  
  # q-value correction
  
  library(qvalue)
  q.obj <- qvalue(p = DE_genes_list$table$PValue, fdr.level = 0.05)
  DE_genes_list$table$qvalue <- q.obj$qvalues
  DE_genes_list$table$sig <- q.obj$significant
  
  assign(paste0("DE_genes_list_" ,contrast), DE_genes_list, envir = .GlobalEnv)
  
  # Save DE list rds and excel
  saveRDS(DE_genes_list, 
          file = paste0("./RNAseq/data/DE_genes_list_", rds_filename_contr))
  
  table_dir <- "./RNAseq/tables/"
  if (!dir.exists(table_dir)) {
    # Create the folder
    dir.create(table_dir)
    message(paste0("Folder ", table_dir ," created."))
  }
  xlsx_filename <- paste0("IMZ_", contrast,".xlsx")
  
  write_xlsx(DE_genes_list$table, path = paste0("./RNAseq/tables/DE_genes_list_",xlsx_filename))
  
  
  is.de <- decideTests(lrt, 
                       p.value = 0.05,
                       adjust.method = "BH")
  summary(is.de)
  
  # Plot log-fold change against log-counts per million, with DE genes highlighted
  plotMD(lrt, status = is.de)
  
  
  # # Quasi-Likelihood tests
  # fitQL <- glmQLFit(y, design, robust=TRUE)
  # plotQLDisp(fitQL)
  # 
  # 
  # qlf <- glmQLFTest(fitQL, 
  #                   # contrast = con[,"sex"]
  #                   )
  # 
  # topTags(qlf, p.value = 0.1)
  # 
  # summary(decideTests(qlf, p.value = 0.1))
  
  
  
  
  # Gene Ontology Gene Set Enrichment Analysis
  
  # Create a metric for the ranked list of all genes
  # In this case, the test statistics with the sign of the log2foldchange
  sign <- sign(lrt$table$logFC)
  stat <- lrt$table$LR
  
  # Create a ranked list for the GSEA
  gsea_list <- stat*sign
  names(gsea_list) <- rownames(lrt$table)
  gsea_list <- gsea_list[order(gsea_list, decreasing = TRUE)]
  
  # Load required packages
  if (!require("clusterProfiler")) {
    BiocManager::install("clusterProfiler")
  }
  
  library(org.xenTro.eg.db)
  
  
  # Perform Gene Set Enrichment Analysis
  gseaGO <- gseGO(gsea_list,
                  ont = "ALL",
                  OrgDb = org.xenTro.eg.db,
                  keyType = "ENSEMBL",
                  pvalueCutoff = 0.05,
                  pAdjustMethod = "BH",
                  by = "fgsea"
  )
  
  # view(gseaGO@result)
  saveRDS(gseaGO, 
          file = paste0("./RNAseq/data/edgeR_gseaGO_", rds_filename_contr))
  
  gseaGO_r <- setReadable(gseaGO, OrgDb = org.xenTro.eg.db, keyType = "ENSEMBL")
  
  assign(paste0("gseaGO_R_" ,contrast), gseaGO_r, envir = .GlobalEnv)
  
  
  write_xlsx(gseaGO_r@result, path = paste0("./RNAseq/tables/edgeR_gseaGO_list_", xlsx_filename))
  
  # KEGG GSEA
  
  if (!require("biomaRt")) {
    BiocManager::install("biomaRt")
  }
  
  mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")
  
  convert_ensembl_to_ens_df <- function(ensembl_genes_df) {
    
    # Convert ENSEMBL ID to Entrez ID using clusterProfiler::bitr
    
    ens_to_entrez <- bitr(ensembl_genes_df$ensembl_gene_id, "ENSEMBL", "ENTREZID", org.xenTro.eg.db, drop = TRUE) %>%
      left_join(ensembl_genes_df, by = c("ENSEMBL" = "ensembl_gene_id"))
    
    # Get gene names for Entrez IDs and join in the df
    
    # entrez_names <- getBM(attributes = c("entrezgene_accession", 'entrezgene_id', "entrezgene_description"),
    #                       filters = 'entrezgene_id',
    #                       values = ens_to_entrez$ENTREZID,
    #                       uniqueRows = TRUE,
    #                       mart = mart) %>%
    #   distinct()
    # 
    # entrez_names$entrezgene_id <- as.character(entrez_names$entrezgene_id)
    # 
    # ens_to_entrez <- ens_to_entrez %>%
    #   left_join(entrez_names, by = c("ENTREZID" = "entrezgene_id"))
    
    return(ens_to_entrez)
  }
  
  kegg_df <- lrt$table %>%
    rownames_to_column(var = "ensembl_gene_id")
  
  gsea_list_df_entrez <- convert_ensembl_to_ens_df(kegg_df)
  
  gsea_list_entrez <- gsea_list_df_entrez$LR
  names(gsea_list_entrez) <- gsea_list_df_entrez$ENTREZID
  gsea_list_entrez <- gsea_list_entrez[order(gsea_list_entrez, decreasing = TRUE)]
  
  kegg_gsea <- gseKEGG(geneList     = gsea_list_entrez,
                       organism     = 'xtr',
                       minGSSize    = 10,
                       pvalueCutoff = 0.05,
                       verbose      = FALSE)
  
  
  
  
  # view(kegg_gsea@result)
  saveRDS(kegg_gsea, 
          file = paste0("./RNAseq/data/edgeR_gseaKEGG_", rds_filename_contr))
  
  kegg_gsea_r <- setReadable(kegg_gsea, OrgDb = org.xenTro.eg.db, keyType = "ENTREZID")
  
  assign(paste0("kegg_gsea_r_" ,contrast), kegg_gsea_r, envir = .GlobalEnv)
  
  write_xlsx(kegg_gsea_r@result, path = paste0("./RNAseq/tables/edgeR_gseaKEGG_list_", xlsx_filename))
  
}

contrs <- colnames(contr)

for (c in  contrs) {
  lrt_pipeline(c)
}

