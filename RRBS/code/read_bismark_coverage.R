if (!require("tidyverse", quietly = TRUE)) {
  install.packages("tidyverse")
}

if (!require("BiocManager", quietly = TRUE)){
  install.packages("BiocManager")
}

if (!require("methylKit", quietly = TRUE)){
  BiocManager::install("methylKit")
}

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
s <- function (x) split(x, x$treatment)

targets_split <- lapply(split, FUN =  s)


# Read the listed files into a methylRawList object making sure the other parameters are filled in correctly.
read_bismark_coverage <- function(group1_path, group1_names, group2_path, group2_names) {
  methRead(as.list(c(group1_path, group2_path)),
                    sample.id = as.list(c(group1_names, group2_names)),
                    pipeline = "bismarkCoverage",
                    assembly = "xenTro10",
                    treatment = c(rep(0, length(group1_names)), rep(1, length(group2_names))),
                    header = FALSE,
                    mincov = 3
  )
}

# myobj <- read_bismark_coverage(control_path, control_sample, imz_path, imz_sample)
# myobj <- read_bismark_coverage(male_path, male_sample, female_path, female_sample)
# myobj <- read_bismark_coverage(control_male_path, control_male_sample, imz_male_path, imz_male_sample)


# Summarize methylated/unmethylated base counts over 100bp tilling windows accross genome
# myobj.tile <- tileMethylCounts(myobj.brain, win.size = 100, step.size = 100)