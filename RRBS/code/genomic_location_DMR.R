if (!require("genomation", quietly = TRUE)){
  install.packages("genomation")
}

if (!require("jsonlite", quietly = TRUE)){
  install.packages("jsonlite")
}

# Genome locations
# First load the annotation data; i.e the coordinates of promoters, TSS, intron and exons
ensembl_gtf2bed12_file <- "RRBS/annotations/Xtro10_ensemble_gtf2bed_assembly_chr.bed"

if (!file.exists(ensembl_gtf2bed12_file)) {
  source("RRBS/code/chromAlias_gtf2bed12.R")
}

ensembl_anot <- readTranscriptFeatures(ensembl_gtf2bed12_file, up.flank = 2000, down.flank = 2000) # 2000bp flank regions correspond to promoters. Upstream for + strand, downstream for - strand

# Annotate hypermethylated CpGs ("target") with promoter/exon/intron
# information ("feature"). This function operates on GRanges objects, so we # first coerce the methylKit object to GRanges.
meth_diff_cut_annotated <- annotateWithGeneParts(target = as(meth_diff_cut,"GRanges"),
                                              feature = ensembl_anot, intersect.chr = TRUE, strand = TRUE)

# latest_release <- fromJSON('http://rest.ensembl.org/info/software?content-type=application/json')$release
# 
# # Define the file paths
# gff_file <- paste0("./annotations/Xenopus_tropicalis.UCB_Xtro_10.0.", latest_release, ".gff3.gz")
# 
# if (!file.exists(gff_file)) {
#   source("code/download_gff3.R")
# }
# 
# gff_to_granges <- function (gff.file, filter = NULL, zero.based = FALSE, ensembl = FALSE) # modified genomation::gffToGRanges, to match the 
# {
#   gff = rtracklayer::import(gff.file)
#   if (zero.based) 
#     gff$start = gff$start + 1
#   if (ensembl) 
#     seqlevels(gff) = paste("Chr", seqlevels(gff), sep = "")
#   if (!is.null(filter)) {
#     if (!any(gff$type == filter)) 
#       stop(paste(filter, "category does not exist in the gff file"))
#     gff = gff[grepl(filter, gff$type)]
#   }
#   return(gff)
# }
# 
# gene_obj <- gff_to_granges(gff_file, ensembl = TRUE)         
# 
# head(gene_obj)                                                                                                                                        
# split <- as(split(gene_obj, gene_obj$type), "GRangesList")                                                                                                
# head(split)                                                                                                                                              
# 
# meth_diff_cut_annotated <- annotateWithFeatures(as(meth_diff_cut,"GRanges"), split)
# 













gen_regions <- getTargetAnnotationStats(meth_diff_cut_annotated, percentage=FALSE,precedence=TRUE) %>% t %>% data.frame

# Summary of target set annotation
meth_diff_cut_annotated

meth_diff_cut_annotated_dir <- paste0("RRBS/data/meth_diff_cut_annotated",file_path_name,".rds")
saveRDS(meth_diff_cut_annotated, ascii=FALSE, file = meth_diff_cut_annotated_dir)

# View the distance to the nearest Transcription Start Site; the target.row column in the output indicates the row number in the initial target set
dist_tss <- getAssociationWithTSS(meth_diff_cut_annotated)
# hist(dist_tss$dist.to.feature)

# See whether the differentially methylated CpGs are within promoters,introns or exons; the order is the same as the target set
feature.sum <- genomation::getMembers(meth_diff_cut_annotated)
apply(feature.sum, 2, FUN = sum)

feature.dmr <- feature.sum %>% data.frame %>%
  mutate(location = case_when(
    prom == 1 ~ "promoter",
    exon == 1 ~ "exon",
    intron == 1 ~ "intron",
    TRUE ~ "intergenic"
  ))

# This can also be summarized for all differentially methylated CpGs
plot_genomic_location <- function() {genomation::plotTargetAnnotation(meth_diff_cut_annotated, main = "Genomic Features")}

tiff(paste0("RRBS/figures/genomic_location_", file_path_name, ".tiff"),
     width = 2000,
     height = 2000,
     units = "px",
     pointsize = 12,
     compression = "none",
     bg = "white",
     res = 300
)

plot_genomic_location()

dev.off()
