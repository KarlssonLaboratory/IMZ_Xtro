library(clusterProfiler)
library(org.xenTro.eg.db)
library(writexl)


ov_analysis <- function (up_genes, down_genes, tissue_sex) {
  
  qvalueCutoff <- 0.05
  
  go_overrep_down <- enrichGO(gene          = down_genes$GeneID,
                              OrgDb         = org.xenTro.eg.db,
                              keyType = "ENSEMBL",
                              ont           = "ALL",
                              pAdjustMethod = "BH",
                              qvalueCutoff = qvalueCutoff,
                              readable      = TRUE,
                              minGSSize = 10,
                              maxGSSize = 500)
  
  # go_overrep_down@result |> View()
  
  
  go_overrep_up <- enrichGO(gene          = up_genes$GeneID,
                            OrgDb         = org.xenTro.eg.db,
                            keyType = "ENSEMBL",
                            ont           = "ALL",
                            pAdjustMethod = "BH",
                            qvalueCutoff = qvalueCutoff,
                            readable      = TRUE,
                            minGSSize = 10,
                            maxGSSize = 500)
  
  # go_overrep_up@result |> View()
  
  
  library(tidyverse)
  library(org.xenTro.eg.db)
  convert_ensembl_to_ens_df <- function(ensembl_genes_df) {
    
    # Convert ENSEMBL ID to Entrez ID using clusterProfiler::bitr
    
    ens_to_entrez <- bitr(ensembl_genes_df$GeneID, "ENSEMBL", "ENTREZID", org.xenTro.eg.db, drop = TRUE) %>%
      left_join(ensembl_genes_df, by = c("ENSEMBL" = "GeneID"))
    
    # Get gene names for Entrez IDs and join in the df
    
    mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")
    
    entrez_names <- biomaRt::getBM(attributes = c("entrezgene_accession", 'entrezgene_id', "entrezgene_description"),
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
  
  entrez_up <- convert_ensembl_to_ens_df(up_genes)
  
  kegg_ov_up <- enrichKEGG(gene         = entrez_up$ENTREZID,
                           organism     = 'xtr',
                           qvalueCutoff = qvalueCutoff,
                           pAdjustMethod = "BH",
                           minGSSize = 10,
                           maxGSSize = 500,
                           use_internal_data = FALSE)
  # View(kegg_ov_up@result)
  
  kegg_ov_up <- kegg_ov_up |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID") |>
    mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))
  
  kegg_ov_up@result <- kegg_ov_up@result |> dplyr::filter(qvalue <= qvalueCutoff)
  
  entrez_down <- convert_ensembl_to_ens_df(down_genes)
  
  kegg_ov_down <- enrichKEGG(gene         = entrez_down$ENTREZID,
                             organism     = 'xtr',
                             qvalueCutoff = 0.05,
                             pAdjustMethod = "BH",
                             minGSSize = 10,
                             maxGSSize = 500,
                             use_internal_data = FALSE)
  # View(kegg_ov_down@result)
  
  kegg_ov_down@result <- kegg_ov_down@result |> dplyr::filter(qvalue <= qvalueCutoff)
  
  kegg_ov_down <- kegg_ov_down |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID") |>
    mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))
  
  result_ov <- list()
  result_ov[[tissue_sex]] <- list()
  
  result_ov[[tissue_sex]]$go_up <- go_overrep_up
  result_ov[[tissue_sex]]$go_down <- go_overrep_down
  result_ov[[tissue_sex]]$kegg_up <- kegg_ov_up
  result_ov[[tissue_sex]]$kegg_down <- kegg_ov_down
  
  return(result_ov |> unlist())
}

DE_genes_male <- readRDS("RNAseq/data/DE_genes_list_male.rds")
down_genes_male <- DE_genes_male |> dplyr::filter(adj.P.Val < 0.05 & logFC < 0)
up_genes_male <- DE_genes_male |> dplyr::filter(adj.P.Val < 0.05 & logFC > 0)
ov_liver_male <- ov_analysis(up_genes = up_genes_male, 
                             down_genes = down_genes_male, 
                             "liver_male")

DE_genes_female <- readRDS("RNAseq/data/DE_genes_list_female.rds")
down_genes_female <- DE_genes_female |> dplyr::filter(P.Value < 0.05 & logFC < 0)
up_genes_female <- DE_genes_female |> dplyr::filter(P.Value < 0.05 & logFC > 0)
ov_liver_female <- ov_analysis(up_genes = up_genes_female, 
                               down_genes = down_genes_female, 
                               "liver_female")

#############


plot_common_ov_terms <- function (ov_result_list, title, min_count, min_n) {
  ov_result_list <- lapply(ov_result_list, function(element) {
    GeneRatio_number_df <- element@result |>
      rowwise() |>
      mutate(GeneRatio = eval(parse(text = GeneRatio))) |>
      ungroup() # Remove rowwise grouping
    
    GeneRatio_number <- GeneRatio_number_df$GeneRatio
    
    element@result <- element@result |>
      mutate(GeneRatio = GeneRatio_number)|>
      dplyr::filter(Count >= min_count)
    if (!any(names(element@result) == "ONTOLOGY")) {
      element@result$ONTOLOGY <- "KEGG"
    }
    return(element)
  })
  
  result_list <- lapply(ov_result_list, function (i) {i@result})
  
  terms_list <- lapply(ov_result_list, function (i) {i@result$Description})
  
  # Flatten the list into a single vector of all terms
  all_terms <- unlist(terms_list)
  
  # Count the occurrences of each term across all lists
  term_counts <- table(all_terms)
  
  # Filter terms that appear in at least 3 lists
  common_factors <- names(term_counts[term_counts >= min_n]) # minimum number of CpGs showing each term
  
  annotated_data <- ov_result_list
  for (name in names(annotated_data)) {
    # Check if @result is not empty
    if (nrow(annotated_data[[name]]@result) > 0) {
      annotated_data[[name]]@result$group <- factor(name)
      # Assign 'sex' based on the name
      if (grepl("female", name, ignore.case = TRUE)) {
        annotated_data[[name]]@result$sex <- factor("Female")
      } else if (grepl("male", name, ignore.case = TRUE)) {
        annotated_data[[name]]@result$sex <- factor("Male")
      } 
      
      # Modify 'Count' if "down" is in the name
      if (grepl("down", name, ignore.case = TRUE)) {
        annotated_data[[name]]@result$Count <- annotated_data[[name]]@result$Count * -1
        annotated_data[[name]]@result$GeneRatio <- annotated_data[[name]]@result$GeneRatio * -1
      }
    }
  }
  
  
  combined_data <- bind_rows(
    lapply(annotated_data, function (i) {i@result})
  ) 
  
  combined_data$Description <- factor(combined_data$Description, 
                                      levels = c(setdiff(unique(combined_data$Description), common_factors), common_factors))
  
  write_xlsx(combined_data, path = paste0("./RNAseq/tables/ORA_all_",title, ".xlsx"))
  
  only_common <- combined_data |> dplyr::filter(Description %in% common_factors) 
  
  only_common$ONTOLOGY <- factor(only_common$ONTOLOGY, levels = c("BP", "MF", "CC", "KEGG"))
  
  only_common$Description <- factor(only_common$Description, levels = rev(unique(sort(only_common$Description))))
  
  plot_common <- ggplot(only_common, aes(x = GeneRatio, y = Description)) +
    geom_bar(stat="identity", 
             width=0.6, 
             position = position_dodge(width = 1, preserve = "single"), 
             aes(fill=sex)) +
    scale_x_continuous(labels = abs, 
                       limits = c(-max(abs(only_common$GeneRatio)), max(abs(only_common$GeneRatio)))) +
    # geom_point(position = position_dodge(width = 1,preserve = "single") ,aes(x=Count, y=Description, fill = sex), size=3) +
    labs(title = paste0(title, " \nGene Set Over-Representation Analysis")) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
    facet_grid(ONTOLOGY ~ ., scales = "free", space = "free") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey20") +
    xlab("<- Downregulated            GeneRatio             Upregulated ->") + ylab(NULL)
  
  # xlab(expression(atop(scriptstyle("<- Downregulated                           Upregulated ->"                             ), bold("Number of Genes")))) + ylab(NULL)
  
  plot_common
}


ov_liver_list <- c(ov_liver_female, ov_liver_male)

ov_liver_plot <- plot_common_ov_terms(ov_liver_list, "Liver", 3, min_n = 1)
ov_liver_plot

saveRDS(list("liver" = ov_liver_plot), "RNAseq/data/ov_plots.rds")

saveRDS(ov_liver_list, "RNAseq/data/ov_results.rds")


