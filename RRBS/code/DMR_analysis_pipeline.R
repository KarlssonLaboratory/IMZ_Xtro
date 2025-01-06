analysis_name <- "Differentially Methylated Regions"

source("code/read_bismark_coverage.R", echo = TRUE)

analysis_name <- "Differentially Methylated Regions Male"

analysis_object <- "CpG tiles"

# male_names <- c(control_male_sample, imz_male_sample)
# male_names
# 
# batch <- ifelse(grepl("_x", male_names), "NGI", "BEA")
# df_batch <- data.frame(batch= as.factor(batch))


myobj <- read_bismark_coverage(control_male_path, control_male_sample, imz_male_path, imz_male_sample)
# myobj <- read_bismark_coverage(control_female_path, control_female_sample, imz_female_path, imz_female_sample)

# myobj <- read_bismark_coverage(male_path, male_sample, female_path, female_sample)


source("code/chr_names.R", echo = TRUE)

params <- list(min_n = 4L, meth_cut = 10L, qvalue_cut = 0.05, 
               group = "male", analysis = "tiles", tiling_window = 100, tiling_step = 100)

file_path_name <- paste0(params$group, "_cut_", params$meth_cut, "_", params$analysis, params$tiling_window)

#par(mar=c(2,2,2,2))

source("code/qc.R", echo = TRUE)

min_n <- 4L

par(mfrow= c(1,1))

source("code/tiling_windows.R", echo = TRUE)

source("code/filtering.R", echo = TRUE)

source("code/data_structure.R", echo = TRUE)

qvalue_cut <- 0.05
meth_cut <- 10

source("code/differential_methylation.R", echo = TRUE)

source("code/genomic_location_DMR.R", echo = TRUE)

source("code/gene_annotation_overlap_DMR.R", echo = TRUE)

source("code/volcano_plot.R", echo = TRUE)

source("code/circular_plot.R", echo = TRUE)

source("code/gene_ontology_analysis.R", echo = TRUE)

source("code/kegg_analysis.R")
