# RRBS
RRBS <- readRDS("RRBS/data/myobj_united_not_normalized_male_cut_10_min_n_6_CpGs_tile_.rds")
meth_diff <- readRDS("RRBS/data/meth_diff_male_cut_10_min_n_6_CpGs_tile_.rds")
RRBS@sample.ids <- sub("_x", "", RRBS@sample.ids)
# RRBS@sample.ids <- sub("_M_", "-M-", RRBS@sample.ids)
RRBS_ann <- readRDS("RRBS/data/annotated_df_male_cut_10_min_n_6_CpGs_tile_.rds") |>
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
RRBS <- RRBS |> 
  selectByOverlap(
    ranges = meth_diff |> 
      getMethylDiff(difference = 10, qvalue = 0.05) |> 
      GRanges() )
##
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

modcombat = model.matrix(~as.factor(split$M$treatment), data=split$M)

batch = split$M$batch |> factor() |> as.numeric()

combat_M = ComBat(dat=M[, colnames(M) %in% split$M$sample], batch=batch, mod=modcombat, par.prior=FALSE, prior.plots=FALSE)

