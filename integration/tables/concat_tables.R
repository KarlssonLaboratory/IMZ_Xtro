library(tidyverse)
library(readxl)
library(writexl)

gsea <- list.files(path = "RNAseq/tables/", pattern = "gseaGO|gseaKEGG", full.names = TRUE)
gsea <- gsea[!grepl("interaction", gsea)]

excel_list_gsea <- lapply(gsea, read_xlsx)

names(excel_list_gsea) <- basename(gsea) |> str_remove("edgeR_") |> str_remove("_list") |> str_remove(".xlsx")

write_xlsx(excel_list_gsea, "integration/tables/GSEA_all.xlsx")

###########

DE <- list.files(path = "RNAseq/tables/", pattern = "DE_genes_list", full.names = TRUE)
DE <- DE[!grepl("interaction", DE)]

excel_DE_list <- lapply(DE, read_xlsx)

excel_DE_list <- lapply(excel_DE_list, function (x) {x[, !colnames(x) %in% c("qvalue", "sig")]})

names(excel_DE_list) <- basename(DE) |> str_remove("DE_genes_list_")|> str_remove(".xlsx")

write_xlsx(excel_DE_list, "integration/tables/DE_genes_all.xlsx")

##############################################


DMC <- list.files(path = "RRBS/tables/", pattern = "DMR_", full.names = TRUE)

excel_DMC_list <- lapply(DMC, read_xlsx) |>
  lapply(function (x) {x |> mutate("Locus" = paste0(seqnames, "-", start)) |>
      dplyr::select(Locus, mcols.meth.diff, mcols.pvalue ,mcols.qvalue, everything()) |>
      dplyr::rename("methylation difference (%)" = mcols.meth.diff,
                    p.value = mcols.pvalue,
                    q.value = mcols.qvalue
      )
  }
  ) 

names(excel_DMC_list) <- basename(DMC) |> str_remove("DMR_")|> str_remove("_cut_10_min_n_\\d+_CpGs_tile_\\.xlsx") |> str_remove("_cut_10_min_n__CpGs_tile_\\.xlsx")

write_xlsx(excel_DMC_list, "Integration/tables/DMC_all.xlsx")
