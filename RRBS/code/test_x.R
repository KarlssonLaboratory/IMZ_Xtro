myobj <- read_bismark_coverage(male_path, male_sample,
                               female_path, female_sample)

grep_x <- function (i){
  out <- !grepl("_x", i)
  out
  }

grep_x(control_male_path)

control_male_path <- control_male_path[grep_x(control_male_path)]
control_male_sample <- control_male_sample[grep_x(control_male_sample)]

imz_male_path <- imz_male_path[grep_x(imz_male_path)]
imz_male_sample <- imz_male_sample[grep_x(imz_male_sample)]

male_path <- male_path[grep_x(male_path)]
male_sample <- male_sample[grep_x(male_sample)]


#################################
# test old alignment

file_path <- list.files("./.methylation_coverage_old/", full.names = TRUE)
file_name <- list.files("./.methylation_coverage_old/")
