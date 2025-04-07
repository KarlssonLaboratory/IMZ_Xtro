library(readxl)
library(writexl)

RRBS <- read_excel("integration/tables/mapping_statistics.xlsx", sheet = 1)
RNAseq <- read_excel("integration/tables/mapping_statistics.xlsx", sheet = 2)


# Convert ID column to character to ensure compatibility
RRBS_stats <- RRBS %>% mutate(ID = as.character(ID))
RNAseq_stats <- RNAseq %>% mutate(ID = as.character(ID))

# Extract unique sample IDs
rrbs_ids <- RRBS_stats %>% select(1:4) %>% mutate(Dataset = "RRBS")
rnaseq_ids <- RNAseq_stats %>% select(1:4) %>% mutate(Dataset = "RNAseq")

# Merge datasets and classify presence
Samples <- full_join(rrbs_ids, rnaseq_ids, by = c("ID", "Sex", "Treatment", "Tissue"), suffix = c("_RRBS", "_RNAseq")) %>%
  mutate(Present_in = case_when(
    !is.na(Dataset_RRBS) & !is.na(Dataset_RNAseq) ~ "Both",
    !is.na(Dataset_RRBS) ~ "RRBS only",
    !is.na(Dataset_RNAseq) ~ "RNAseq only"
  )) %>%
  select(1:4, Present_in)

final <- list("Samples" = Samples, RRBS_stats = RRBS_stats, RNAseq_stats = RNAseq_stats)

write_xlsx(final, "integration/tables/samples_and_mapping_stats.xlsx")

summary_table <- Samples %>%
  group_by(Tissue, Sex, Treatment) %>%
  summarize(
    `RRBS (n)` = sum(Present_in %in% c("RRBS only", "Both")),
    `RNAseq (n)` = sum(Present_in %in% c("RNAseq only", "Both")),
    `Both (n)` = sum(Present_in == "Both"),
    .groups = "drop"
  )

clipr::write_clip(summary_table)
