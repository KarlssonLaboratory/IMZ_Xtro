library(tidyverse)

source("RRBS/code/read_bismark_coverage.R")

rm(list = setdiff(ls(), "targets"))

bismark <- read.table("RRBS/data/multiqc_bismark_alignment.txt", header = T)

conv_rate <- read.table("RRBS/data/bs_conversions_awk.csv", head= T, sep = ",")



targets <- targets |> mutate(animal_ID = factor(str_extract(sample, "\\d+"))
)

library(dplyr)


bismark <- bismark |>
  mutate(Sample = str_remove(Sample, "_1_val_1"),
         animal_ID = factor(str_extract(Sample, "\\d+")),
         tissue = "liver"
         ) |>
  left_join(conv_rate, by = join_by(Sample == sample_name)) |>
  left_join(targets, by = join_by(animal_ID))

bismark <- bismark |>
  dplyr::select(
    # Keep the first column, then reorder tissue and treatment to 2nd and 3rd
    animal_ID, tissue, sex, treatment, everything(), -Sample) |>
  arrange(tissue, sex, treatment, animal_ID)

bismark |>
  # group_by(tissue) |>
  summarize(
    mean_unmeth_conv = mean(unmeth_conversion),
    mean_unmeth_conv_sd = sd(unmeth_conversion)
  )
M <- 10^6


final_bismark <- bismark |>
  mutate("ID" = animal_ID,
         "Sex" = sex,
         "Treatment" = treatment,
         "Tissue" = tissue,
         "Total Reads (million)" = total_reads / M,
         "Unequely Aligned Reads (million)" = aligned_reads / M,
         "Ambiguosly Aligned Reads (million)" = ambig_reads / M,
         "Unaligned Reads (million)" = no_alignments / M,
         "Mapping Efficiency (%)" = percent_aligned,
         "Total Cs (million)" = total_c / M,
         "Methylated CpGs (%)" = percent_cpg_meth,
         "Methylated CHGs (%)" =  percent_chg_meth,
         "Methylated CHHs (%)" = percent_chh_meth,
         "Bisulfite Conversion Rate (%)" = unmeth_conversion
  ) %>%
  dplyr::select((ncol(bismark)+1):(ncol(.))) %>%
  mutate_if(is.numeric, round, 2) %>%
  arrange(Tissue, Sex, Treatment, ID)




###################################

star <- read.table("RNAseq/data/multiqc_star.txt", header = T)

star <- star |>
  mutate(
    tissue = "liver",
    sex = case_when(
      str_detect(Sample, "-M-") ~ "M",
      str_detect(Sample, "-F-") ~ "F"
    ),
    treatment = case_when(
      str_detect(Sample, "-Ctr") ~ "Ctr",
      str_detect(Sample, "-Mid") ~ "IMZ"
    ),
    ID = as.numeric(str_extract(Sample, "\\d+"))  # Extract only numbers
  ) |>
  dplyr::select(
    # Keep the first column, then reorder tissue and treatment to 2nd and 3rd
    ID, tissue, sex, treatment, everything(), -Sample)|>
  arrange(tissue, sex, treatment, ID)


library(writexl)



final_star <- star |>
  mutate("ID" = ID,
         "Sex" = sex,
         "Treatment" = treatment,
         "Tissue" = tissue,
         "Total Reads (million)" = total_reads / M,
         "Unequely Aligned Reads (million)" = uniquely_mapped / M,
         "Ambiguosly Aligned Reads (million)" = multimapped / M,
         "Unaligned Reads (million)" = (unmapped_mismatches+unmapped_tooshort+unmapped_other) / M,
         "Mapping Efficiency (%)" = uniquely_mapped_percent,
         
  ) %>%
  dplyr::select(c(1,(ncol(star)+1):(ncol(.)))) %>%
  mutate_if(is.numeric, round, 2) %>%
  arrange(Tissue, Sex, Treatment)



both <- list(RRBS_Bismark_mapp_stats = final_bismark, RNAseq_STAR_mapp_stats = final_star)


write_xlsx(both, path = "integration/tables/mapping_statistics.xlsx", col_names = T, format_headers = T)


