chr_alias <- read.table("RRBS/annotations/xenTro10chromAlias.txt.gz")

chr_alias <- chr_alias %>% 
  pivot_wider(names_from = V3, values_from = V1) %>% 
  dplyr::rename(ucsc = V2) %>%
  mutate(ensembl = genbank) %>%
  mutate(ensembl = ifelse(row_number() %in% 1:11, c(1, 10, 2, 3, 4, 5, 6, 7, 8, 9, "MT"), ensembl))

chr.name1 <- as.list(chr_alias$ensembl)
chr.name2 <- as.list(chr_alias$assembly)

for(i in 1:length(myobj)){
  for(x in 1:length(chr.name1)){
    myobj[[i]]$chr[myobj[[i]]$chr == chr.name1[[x]]] <- chr.name2[[x]]
  }}
