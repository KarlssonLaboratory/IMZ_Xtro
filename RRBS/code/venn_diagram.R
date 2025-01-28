library(ggVennDiagram)
library(methylKit)

meth_cut <- 10
qvalue_cut <- 0.05


meth_diff_sig_lf <- readRDS("RRBS/data/meth_diff_female_cut_10_min_n__CpGs_tile_.rds") |> 
  getMethylDiff(
    difference = meth_cut,
    qvalue = qvalue_cut) |> 
  methylKit::getData() |>
  mutate(loc = paste0(chr,":", start,"-", end))

meth_diff_sig_lm <- readRDS("RRBS/data/meth_diff_male_cut_10_min_n_6_CpGs_tile_.rds") |> 
  getMethylDiff(
    difference = meth_cut,
    qvalue = qvalue_cut) |> methylKit::getData()|>
  mutate(loc = paste0(chr,":", start,"-", end))

x <- list(`Liver Male` = meth_diff_sig_lm$loc,
          `Liver Female` = meth_diff_sig_lf$loc
)

# Generate the Venn diagram
venn_DMC <- ggVennDiagram(
  x,
  category.names = c("Liver \nMale", "Liver \nFemale"),
  # category.names = c("Brain \nFemale","Brain \nMale", "Liver \nFemale", "Liver \nMale"),
  # force_upset = TRUE,
  relative_width = 0.1,
  label_alpha = 0,
  label_size = 3.5,
  label_percent_digit = 2
) + scale_fill_gradient(low = "white", high = "salmon") + 
  coord_cartesian(clip="off")

library(ggvenn)

venn_DMC <- ggvenn(x) + coord_fixed(clip="off")

saveRDS(venn_DMC, "RRBS/data/venn_diagram.rds")



lf_diff_meth <- readRDS("RRBS/data/annotated_df_female_cut_10_min_n__CpGs_tile_.rds")
lm_diff_meth <- readRDS("RRBS/data/annotated_df_male_cut_10_min_n_6_CpGs_tile_.rds")




x_gene <- list(liver_male = lm_diff_meth$feature,
               liver_female = lf_diff_meth$feature
)

venn_gene <- ggVennDiagram(
  x_gene,
  category.names = c("Liver \nMale", "Liver \nFemale"),
  label_alpha = 0,
  label_percent_digit = 2
) + scale_fill_gradient(low = "white", high = "salmon")
venn_gene
