if (!require("circlize", quietly = TRUE)){
  install.packages("circlize")
}

if (!require("svglite", quietly = TRUE)){
  install.packages("svglite")
}

if (!require("biomaRt")) {
  BiocManager::install("biomaRt")
}

circos_plot_func <- function (DE_genes_list, sex, tissue = tissue_analysis, padj_cut = 0.05, log2FC_cut = 0) {
  
  plot_table <- DE_genes_list %>%
    mutate(diff_expression = case_when(adj.P.Val <= padj_cut & logFC > log2FC_cut ~ "Upregulated",
                                       adj.P.Val <= padj_cut & logFC < log2FC_cut ~ "Downregulated",
                                       TRUE ~ "N.S"
    )
    )
  
  
  mart <- readRDS("./RNAseq/annotations/biomart_xenTro10.rds")
  
  gene_pos <- getBM(attributes = c("ensembl_gene_id",
                                   "external_gene_name",
                                   "gene_biotype"
  ),
  filters = 'ensembl_gene_id',
  values = plot_table$GeneID,
  uniqueRows = TRUE,
  mart = mart)
  
  circos_table <- plot_table %>%
    left_join(gene_pos, by = join_by(GeneID == ensembl_gene_id))
  
  log2FC_cut <- 0
  padj_cut <- 0.05
  
  color_up <- "#E41A1C"
  color_down <- "#377EB8"
  color_ns <- "#D3D3D3"
  
  
  # Prepare df, and remove genes that are in scaffolds or MT
  circos_df <- circos_table %>% #na.omit() %>%
    dplyr::filter(chromosome_name %in% 1:10) %>%
    mutate(chromosome_name = paste0("chr", chromosome_name)) %>%
    mutate(color = case_when(
      diff_expression == "Upregulated" ~ color_up,
      diff_expression == "Downregulated" ~ color_down,
      diff_expression == "N.S." ~ color_ns)) %>%
    mutate(pointcolor = case_when(
      diff_expression == "Upregulated" ~ "#660000",
      diff_expression == "Downregulated" ~ "#000166")) %>%
    mutate(cex = case_when(
      color == color_up ~ 1,
      color == color_down ~ 1,
      TRUE ~ 0.3))
  
  genes_up <- circos_df %>%
    dplyr::filter(diff_expression == "Upregulated") %>%
    dplyr::select(chromosome_name, start_position, end_position, logFC)
  
  genes_down <- circos_df %>%
    dplyr::filter(diff_expression == "Downregulated") %>%
    dplyr::select(chromosome_name, start_position, end_position, logFC)
  
  bed_list <- list(genes_up, genes_down)
  
  
  ####All genes
  
  genes_all <- circos_df %>%
    dplyr::select(chromosome_name, start_position, end_position, logFC, color, external_gene_name, diff_expression, pointcolor, cex)
  
  annot <- genes_all %>% na.omit() %>%
    dplyr::select(chromosome_name, start_position, end_position, logFC, external_gene_name, diff_expression, pointcolor, cex)
  
  circos_plot <- function() {
    circos.clear()
    
    circos.par(gap.after = c(rep(2, 9), 7), start.degree = 90)
    
    circos.initializeWithIdeogram(plotType = c("labels", "axis"),
                                  species = "xenTro10"
    )
    circos.par("track.height" = 0.5)
    
    circos_list <- genes_all[,1:4]
    y_min <- floor(min(circos_list$logFC) / 0.5) * 0.5
    y_max <- ceiling(max(circos_list$logFC) / 0.5) * 0.5
    y_axis <- seq(y_min, y_max, by = 1)
    
    circos.genomicTrack(circos_list, 
                        stack = FALSE, 
                        ylim = c(y_min, y_max),
                        panel.fun = function(region, value, ...) {
                          cex = genes_all[rownames(value), "cex"]
                          i = genes_all[rownames(value), "color"]
                          for(h in y_axis) {
                            circos.lines(CELL_META$cell.xlim, c(h, h), lty = 3, col = "#E7E7E7")
                          }
                          circos.genomicPoints(region, value, cex = cex, pch = 16, col = i, bg = i, ...)
                          circos.lines(CELL_META$cell.xlim, c(0, 0), col = "#888888", lwd = 1, lty = "dotted")
                          circos.yaxis(side = "left", 
                                       at = y_axis,
                                       labels = paste0(y_axis),
                                       sector.index = get.all.sector.index()[1], 
                                       labels.cex = 0.3
                          )
                        })  
    # circos.genomicLabels(annot, labels.column = 5, cex = 1, col= annot$pointcolor, line_lwd = 1, line_col="grey10",
    #                      side="inside", connection_height=0.025, labels_height=0.05, padding = 0.8)
    
  }
  
  return(circos_plot())
  
  # tiff(paste0("./RNAseq/figures/circos_plot_",analysis_name,".tiff"), 
  #      width = 2000, 
  #      height = 2000, 
  #      units = "px", 
  #      pointsize = 12,
  #      compression = "none",
  #      bg = "white",
  #      res = 300
  # ) 
  # 
  # circos_plot()
  # 
  # dev.off()
  # 
  # svglite(paste0("./RNAseq/figures/circos_plot_",analysis_name,".svg"), 
  #         width = 16,
  #         height = 16,
  #         scaling = 2)
  # 
  # circos_plot()
  # 
  # dev.off()
  
}
