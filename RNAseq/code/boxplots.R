DE_bm <- readRDS("RNAseq/data/DE_genes_list_male.rds") |> dplyr::filter(adj.P.Val <= 0.05)
DE_bf <- readRDS("RNAseq/data/DE_genes_list_female.rds") |> dplyr::filter(P.Value <= 0.05)

counts_b <- readRDS("RNAseq/data/DGEList_filt_norm_IMZ_liver.rds")

# counts_b$counts <- cpm


counts_b_DE <- counts_b[rownames(counts_b$counts) %in% rownames(DE_bm),]


data_b_plot <- t(counts_b_DE$counts) |> as.data.frame()
# data_b_plot$sample <- rownames(data_b_plot)
data_b_plot$sample_id <- counts_b_DE$samples$sample_id
data_b_plot$sex <- counts_b_DE$samples$sex
data_b_plot$treatment <- counts_b_DE$samples$treatment
# data_b_plot$gene_symbol <- counts_b_DE$genes$Symbol

plot_counts <- function (geneENS) {
  
  p <- ggplot(data_b_plot, aes(x = treatment, y = counts_b_DE$counts[geneENS,], fill = sex)) +
    facet_grid(. ~ counts_b_DE$samples$sex, scales = "free_x", space = "free_x") + 
    theme(
      legend.position = "bottom", 
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      #plot.margin = unit(c(1,1,0,1), "mm")), # adjust to fit better with cowplt
      legend.key.height = unit(10, "mm")) + 
    labs(
      # fill = "Treatment",
      title = counts_b_DE$genes[rownames(counts_b_DE$genes) %in% geneENS,]$Symbol,
      # subtitle = pos,
      # caption = geneinfo,
      y = "Counts",
      x = "Treatment") +
    # scale_fill_manual(values = cols) +
    stat_boxplot(
      geom = "errorbar", 
      width = 0.3, 
      position = position_dodge(width = 1)) +
    geom_boxplot(
      outlier.shape = NA, 
      coef = 0, 
      position = position_dodge(width = 1)) +
    geom_point(
      shape = 21, 
      size = 2.5,
      # position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0, dodge.width = 1),
      # show.legend = FALSE
    ) +
    scale_y_log10()
  
  return(p)
}

for (i in sample(1:10)) {
  
  plot_counts(rownames(counts_b_DE$gene)[i]) |> view()
  
}

plot_counts(rownames(counts_b_DE$gene)[10])

plot_counts("ENSXETG00000034223")

######################################################
library(edgeR)
E <- cpm(counts_b, log=TRUE, prior.count=1)

voom_b <- readRDS("RNAseq/data/voomWithQualityWeights_IMZ_liver.rds")
voom_b_DE <- voom_b[rownames(voom_b$E) %in% rownames(DE_bf),]


data_b_plot <- t(voom_b_DE$E) |> as.data.frame()
# data_b_plot$sample <- rownames(data_b_plot)
data_b_plot$sample_id <- voom_b_DE$targets$sample_id
data_b_plot$sex <- voom_b_DE$targets$sex
data_b_plot$treatment <- voom_b_DE$targets$treatment
# data_b_plot$gene_symbol <- voom_b_DE$genes$Symbol

plot_voom <- function (geneENS) {
  
  p <- ggplot(data_b_plot, aes(x = treatment, y = voom_b_DE$E[geneENS,], fill = sex)) +
    facet_grid(. ~ voom_b_DE$targets$sex, scales = "free_x", space = "free_x") + 
    theme(
      legend.position = "bottom", 
      plot.title = element_text(hjust = 0.5),
      plot.subtitle = element_text(hjust = 0.5),
      #plot.margin = unit(c(1,1,0,1), "mm")), # adjust to fit better with cowplt
      legend.key.height = unit(10, "mm")) + 
    labs(
      # fill = "Treatment",
      title = voom_b_DE$genes[rownames(voom_b_DE$genes) %in% geneENS,]$Symbol,
      # subtitle = pos,
      # caption = geneinfo,
      y = expression(log[10](norm. ~ voom)),
      x = "Treatment") +
    # scale_fill_manual(values = cols) +
    stat_boxplot(
      geom = "errorbar", 
      width = 0.3, 
      position = position_dodge(width = 1)) +
    geom_boxplot(
      outlier.shape = NA, 
      coef = 0, 
      position = position_dodge(width = 1)) +
    geom_point(
      shape = 21, 
      size = 2.5,
      # position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0, dodge.width = 1),
      # show.legend = FALSE
    )
  
  return(p)
}

for (i in 1:10) {
  
  plot_voom(rownames(voom_b_DE$gene)[i]) |> print()
  
}

plot_voom(rownames(voom_b_DE$gene)[1000])

plot_voom("ENSXETG00000018268")
