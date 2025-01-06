
meth_cut <- 10
qvalue_cut <- 0.05

m_meth <- readRDS("data/meth_diff_male_cut_10_min_n_4_tiles_tile_100.rds")
meth_diff_M <- getMethylDiff(m_meth,
                               difference = meth_cut,
                               qvalue = qvalue_cut)
f_meth <- readRDS("data/meth_diff_female_cut_10_min_n_4_tiles_tile_100.rds")
meth_diff_F <- getMethylDiff(f_meth,
                            difference = meth_cut,
                            qvalue = qvalue_cut)

df_male <- getData(meth_diff_M) %>% tidyr::unite("loc", c("chr", "start", "end"), remove = FALSE)

df_female <- getData(meth_diff_F) %>% tidyr::unite("loc", c("chr", "start", "end"), remove = FALSE)

intersect(df_male$loc, df_female$loc)















####################################################################

library(ggVennDiagram)

male <- readRDS("data/annotated_df_male_cut_10_min_n_4_tiles_tile_100.rds")
female <- readRDS("data/annotated_df_female_cut_10_min_n_4_tiles_tile_100.rds")


df_male <- male %>% tidyr::unite("loc", c("seqnames", "start", "end"), remove = FALSE)

df_female <- female %>% tidyr::unite("loc", c("seqnames", "start", "end"), remove = FALSE)

common <- intersect(df_male$feature, df_female$feature)

venn.list.dmr <- list(male = df_male$loc, female = df_female$loc)

ggVennDiagram(venn.list.dmr, category.names = c("Male DMR", "Female DMR"))

venn.list.gene <- list(male = df_male$feature, female = df_female$feature)

ggVennDiagram(venn.list.gene, category.names = c("Male DMR", "Female DMR"))


aa <- df_male[df_male$feature %in% common[-1], ]














# ranges_M <- IRanges(start = meth_diff_M$start,
#                     end = meth_diff_M$end,
#                     names = meth_diff_M$chr)
# 
# ranges_F <- IRanges(start = meth_diff_F$start,
#                     end = meth_diff_F$end,
#                     names = meth_diff_F$chr)
# 
# common <- subsetByOverlaps(ranges_M, ranges_F)




# 
# venn.feature <- df_male[,c(1,7:9,11,19,20,24)] %>%
#   left_join(
#     df_female[,c(1,7:9,11,19,20,24)],
#     by = c("feature" = "feature"), suffix = c(".m", ".f")
#   ) %>% na.omit
# 
# venn.feature %>% datatable
# 
# venn.dmr <- df_male %>%
#   left_join(
#     df_female,
#     by = c("loc" = "loc"), suffix = c(".brain", ".testis")
#   ) %>% na.omit
# 
# venn.dmr %>% datatable

