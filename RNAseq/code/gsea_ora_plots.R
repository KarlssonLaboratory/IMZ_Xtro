library(org.xenTro.eg.db)
library(tidyverse)
library(clusterProfiler)
library(writexl)

go_gsea_L_male <- readRDS("RNAseq/data/edgeR_gseaGO_male.rds") |> setReadable(org.xenTro.eg.db)
go_gsea_L_female <- readRDS("RNAseq/data/edgeR_gseaGO_female.rds") |> setReadable(org.xenTro.eg.db)





kegg_gsea_L_male <- readRDS("RNAseq/data/edgeR_gseaKEGG_male.rds") |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID")|>
  mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))
kegg_gsea_L_female <- readRDS("RNAseq/data/edgeR_gseaKEGG_female.rds") |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID")|>
  mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))


liver_gsea <- list(
  "liver_female_go" = go_gsea_L_female,
  "liver_male_go" = go_gsea_L_male,
  "liver_female_kegg" = kegg_gsea_L_female,
  "liver_male_kegg" = kegg_gsea_L_male
)
#######################################################################
go_gsea_L_male <- readRDS("RNAseq/data/edgeR_gseaGO_male.rds") |> setReadable(org.xenTro.eg.db)
go_gsea_L_female <- readRDS("RNAseq/data/edgeR_gseaGO_female.rds") |> setReadable(org.xenTro.eg.db)





kegg_gsea_L_male <- readRDS("RNAseq/data/edgeR_gseaKEGG_male.rds") |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID")|>
  mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))
kegg_gsea_L_female <- readRDS("RNAseq/data/edgeR_gseaKEGG_female.rds") |> setReadable(OrgDb = org.xenTro.eg.db, keyType = "ENTREZID")|>
  mutate(Description = str_remove(Description, pattern = fixed(" - Xenopus tropicalis (tropical clawed frog)")))


d <- godata('org.xenTro.eg.db', ont="BP")

scale <- scale_color_gradient(name = "Enrichment Score",limits = c(-0.8, 0.8), low = "#357eb9", high = "#df6666")

common_params <- list(
  color = "enrichmentScore",
  showCategory = 30,
  cluster.params = list(
    method = "ward.D", 
    n = 5, 
    label_words_n = 0,
    label_format = 30
  ),
  offset.params = list(
    bar_tree = rel(5), 
    tiplab = 2.8, 
    extend = 0.3, 
    hexpand = 0.1
  ),
  hilight.params = list(
    hilight = TRUE, 
    align = "both"
  )
)


malego <- pairwise_termsim(go_gsea_L_male, showCategory = Inf, method = "Rel", semData = d)
p1 <- do.call(treeplot, c(list(malego), common_params))  + scale

malekegg <- pairwise_termsim(kegg_gsea_L_male, showCategory = Inf)
p2 <- do.call(treeplot, c(list(malekegg), common_params))  + scale

femalego <- pairwise_termsim(go_gsea_L_female, showCategory = Inf, method = "Rel", semData = d)
p3 <- do.call(treeplot, c(list(femalego), common_params))  + scale

femalekegg <- pairwise_termsim(kegg_gsea_L_female, showCategory = Inf)
p4 <- do.call(treeplot, c(list(femalekegg), common_params))  + scale


library(ggpubr)
# gsea <- ggarrange(p1,p2,p3,p4,
#                     labels = LETTERS[1:4],
#                     common.legend = TRUE,
#                     legend = "bottom",
#                   align = "hv"
#                     
# )

gsea <- ggarrange(NULL, NULL, p1, p2, NULL, NULL, p3, p4,
                  labels = c("", "", "Male GO", "Male KEGG", "", "", "Female GO", "Female KEGG"),
                  ncol = 2,
                  nrow = 4,
                  heights = c(0.1, 1, 0.1, 0.98),
                  common.legend = TRUE,
                  legend = "bottom",
                  align = "hv",
                  vjust = 0.75,
                  font.label = list(size = 12, face = "bold", color = "black", vjust = 0, hjust = 0)
)


gsea
source("figures/ggsave_all_formats.R")

ggsave_all_formats(
  plot = gsea,
  filename = "figures/gsea_plot",
  scale = 1,
  width = 40,
  height = 30,
  units = "cm",
  dpi = 300,
  bg = "white"
)

##################################################################
plot_common_gsea_terms_GO_KEGG <- function (ov_result_list, title, min_n, min_count) {
  
  ov_result_list <- lapply(ov_result_list, function(element) {
    element@result <- element@result |>
      mutate(Count = str_count(core_enrichment, "/") + 1) |>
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
  
  # enrichmentScore the occurrences of each term across all lists
  term_enrichmentScores <- table(all_terms)
  
  # Filter terms that appear in at least 3 lists
  common_factors <- names(term_enrichmentScores[term_enrichmentScores >= min_n]) # minimum number of repeating terms
  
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
      
      # Modify 'enrichmentScore' if "down" is in the name
      if (grepl("down", name, ignore.case = TRUE)) {
        annotated_data[[name]]@result$enrichmentScore <- annotated_data[[name]]@result$enrichmentScore * -1
      }
    }
  }
  
  
  combined_data <- bind_rows(
    lapply(annotated_data, function (i) {i@result})
  ) 
  
  combined_data$Description <- factor(combined_data$Description, 
                                      levels = c(setdiff(unique(combined_data$Description), common_factors), common_factors))
  
  write_xlsx(combined_data, path = paste0("./RNAseq/tables/gsea_all_",title, ".xlsx"))
  
  only_common <- combined_data |> dplyr::filter(Description %in% common_factors) 
  
  only_common$ONTOLOGY <- factor(only_common$ONTOLOGY, levels = c("BP", "MF", "CC", "KEGG"))
  
  only_common$Description <- factor(only_common$Description, levels = rev(unique(sort(only_common$Description))))
  
  plot_common <- ggplot(only_common, aes(x = enrichmentScore, y = Description)) +
    geom_bar(stat="identity", 
             width=0.6, 
             position = position_dodge(width = 1, preserve = "single"), 
             aes(fill=sex)) +
    scale_x_continuous(
      # labels = abs, 
      limits = c(-max(abs(only_common$enrichmentScore)), max(abs(only_common$enrichmentScore)))) +
    # geom_point(position = position_dodge(width = 1,preserve = "single") ,aes(x=enrichmentScore, y=Description, fill = sex), size=3) +
    labs(title = paste0(title, " \nGene Set Enrichment Analysis")) +
    theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
    facet_grid(ONTOLOGY ~ ., scales = "free", space = "free") + 
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey20") + ylab(NULL)
  
  # xlab(expression(atop(scriptstyle("<- Downregulated                           Upregulated ->"                             ), bold("Number of Genes")))) + ylab(NULL)
  
  plot_common
}




gsea_liver <- plot_common_gsea_terms_GO_KEGG(liver_gsea, "Liver", min_n = 2, min_count = 2)
gsea_liver

all_gsea_plots <- list("liver" = gsea_liver)
saveRDS(all_gsea_plots, "RNAseq/data/all_gsea_plots.rds")




ov_liver_list <- readRDS("RNAseq/data/ov_results.rds")


all_ov_plots <- readRDS("RNAseq/data/ov_plots.rds")

common_ov_gsea <- function(all_gsea_plots, all_ov_plots, tissues) {
  
  # Loop through each tissue and filter data
  for (tissue in tissues) {
    all_gsea_plots[[tissue]]$data <- all_gsea_plots[[tissue]]$data[all_gsea_plots[[tissue]]$data$Description %in% all_ov_plots[[tissue]]$data$Description, ]
    
    all_ov_plots[[tissue]]$data <- all_ov_plots[[tissue]]$data[all_ov_plots[[tissue]]$data$Description %in% all_gsea_plots[[tissue]]$data$Description, ]
    
    # width <- 30
    # 
    # all_ov_plots[[tissue]]$data$Description <- str_wrap(all_ov_plots[[tissue]]$data$Description, width = width)
    # all_gsea_plots[[tissue]]$data$Description <- str_wrap(all_gsea_plots[[tissue]]$data$Description, width = width)
    # 
  }
  
  # Return the updated lists
  common_ov_gsea <- list("gsea" = all_gsea_plots,
                         "over_representation" = all_ov_plots)
  
  return(common_ov_gsea)
}

result_geneset <- common_ov_gsea(all_gsea_plots, all_ov_plots, tissues = c("liver"))

dodge <- 1

all <- purrr::map(result_geneset, function(f1) {
  
  purrr::map(f1, function(f2) {
    
    
    f2 + geom_bar(stat="identity", width=0.8, position = position_dodge(preserve = "single", width = 1), aes(fill = sex)) +
      geom_point(aes(
        group = sex,
        color = "black"), 
        position = position_dodge(width = dodge), 
        size = 5, shape = 21, fill = "white") +
      geom_text(aes(label=abs(Count),
                    group = sex),       # Ensure labels align with dodged bars
                size = 2.8,
                position=position_dodge(width=dodge)) +
      guides(fill = guide_legend(title = NULL)) +
      scale_color_manual(
        name = NULL,
        values = 1,  # Circle shape
        labels = "Number of Genes") +
      theme(axis.text.y = element_text(lineheight = 1.5),
            legend.position = "bottom")
    
  })
})


library(tidyverse)
library(cowplot)
library(ggpubr)

# lg <- get_legend(ovr$brain)

figure5 <- ggarrange(all$gsea$liver, all$over_representation$liver,
                     labels = LETTERS[1:2],
                     common.legend = TRUE,
                     # legend.grob = lg,
                     legend = "bottom"
                     
)

source("figures/ggsave_all_formats.R")

ggsave_all_formats(
  plot = figure5,
  filename = "figures/common_gsea_ovr",
  scale = 1,
  width = 40,
  height = 30,
  units = "cm",
  dpi = 300,
  bg = "white"
)