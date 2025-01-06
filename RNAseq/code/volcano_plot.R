if (!require("tidyverse")) {
  install.packages("tidyverse")
}


# Volcano Plot

# plot_table <- res_df_annot %>% na.omit 
# plot_table$gene_expression <- factor(plot_table$gene_expression, levels = c( "Upregulated", "Downregulated", "N.S."))

volcano_plot <- function (DE_genes_list, sex, tissue = "Liver", padj_cut = 0.05, log2FC_cut = 0) {
  
  plot_table <- DE_genes_list %>%
    mutate(diff_expression = case_when(adj.P.Val <= padj_cut & logFC >= log2FC_cut ~ "Upregulated",
                                       adj.P.Val <= padj_cut & logFC <= log2FC_cut ~ "Downregulated",
                                       TRUE ~ "N.S."
    )
    )
  plot_table$diff_expression <- factor(plot_table$diff_expression, levels = c( "Upregulated", "Downregulated", "N.S."))
  
  # Count the number of upregulated, downregulated, and non-significant genes
  upregulated_count <- sum(plot_table$diff_expression == "Upregulated")
  downregulated_count <- sum(plot_table$diff_expression == "Downregulated")
  ns_count <- sum(plot_table$diff_expression == "N.S.")
  
  # Create labels with counts formatted in a new line and shifted slightly to the right
  labels <- c(
    paste("Upregulated", "\n", upregulated_count),
    paste("Downregulated", "\n", downregulated_count),
    paste("N.S.", "\n", ns_count)
  )
  
  # Create a data frame with dummy points for missing categories (for the legend)
  if (upregulated_count == 0 | downregulated_count == 0) {
    dummy_data <- data.frame(
      logFC = NA,  # Place these points far away from the plot range
      P.Value = NA,
      diff_expression = factor(c("Upregulated", "Downregulated", "N.S."), levels = c("Upregulated", "Downregulated", "N.S."))
    )
    # Create a new dummy data frame with all columns from plot_table, filled with NA where necessary
    complete_dummy_data <- data.frame(matrix(NA, nrow = nrow(dummy_data), ncol = length(names(plot_table))))
    names(complete_dummy_data) <- names(plot_table)
    
    # Fill in the known columns from dummy_data
    complete_dummy_data[1:nrow(dummy_data), names(dummy_data)] <- dummy_data
    
    # Ensure diff_expression is a factor in complete_dummy_data
    complete_dummy_data$diff_expression <- factor(c("Upregulated", "Downregulated", "N.S."), levels = levels(dummy_data$diff_expression))
    
    # Add dummy points to the plot data
    plot_table <- bind_rows(
      plot_table,
      complete_dummy_data
    )
  }
  
  
  #ggplot
  volcano_plot <- ggplot(data=plot_table, aes(x=logFC, y=-log10(P.Value), fill = diff_expression)) +
    geom_point(shape = 21, size = 2, stroke = 0.1) + 
    theme_minimal() +
    scale_color_manual(values=c("black", "black", "black")) +
    scale_fill_manual(values=c(Upregulated = "#E41A1C", Downregulated = "#377EB8", N.S. = "gray"),
                      labels = labels, drop = FALSE) +
    {if (log2FC_cut > 0) geom_vline(xintercept=c(-log2FC_cut, log2FC_cut), col="gray57", linetype = "longdash")} +
    labs(title = paste("Volcano Plot", sex ,tissue),
         subtitle =paste0("p.adj < ",
                          as.character(padj_cut),
                          " & |log2FC| >= ",
                          as.character(log2FC_cut))) +
    xlab("log2FoldChange")
  
  analysis_name <- paste0(tissue, "_", sex)
  
  
  saveRDS(volcano_plot, paste0("./RNAseq/data/volcano_plot_edgeR_", analysis_name, ".rds"))
  
  
  fig_dir <- "./RNAseq/figures/"
  # Remove rRNA genes
  if (!dir.exists(fig_dir)) {
    # Create the folder
    dir.create(fig_dir)
    message(paste0("Folder ", fig_dir ," created."))
  }
  
  ggsave(filename = paste0("volcano_plot_edgeR", analysis_name, ".png"),
         path = "./RNAseq/figures/",
         plot = volcano_plot,
         device = "png",
         scale = 2, 
         dpi = 300,
         width = 15,
         height = 10,
         units = "cm",
         bg = "white")
  
  ggsave(filename = paste0("volcano_plot_edgeR", analysis_name, ".svg"),
         path = "./RNAseq/figures/",
         plot = volcano_plot,
         device = "svg",
         scale = 2, 
         dpi = 300,
         width = 15,
         height = 10,
         units = "cm",
         bg = "white")
  
  return(volcano_plot)
  
}

vp_f <- volcano_plot(DE_genes_list = DE_genes_list_female, sex = "female", tissue = "Liver")
vp_m <- volcano_plot(DE_genes_list = DE_genes_list_male, sex = "male", tissue = "Liver")
vp_int <- volcano_plot(DE_genes_list = DE_genes_list_interaction_F.M, sex = "interaction_F.M", tissue = "Liver")

all_v <- cowplot::plot_grid(vp_f, vp_m, vp_int, nrow = 3, ncol = 1)
