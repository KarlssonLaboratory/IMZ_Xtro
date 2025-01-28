godata <- clusterProfiler:::get_GO_data(org.xenTro.eg.db, ont = "ALL", keytype = "ENSEMBL")
KEGG_DATA <- clusterProfiler:::prepare_KEGG("xtr", "KEGG", "kegg")

camera_male <- camera(y, index = go_gsea_L_male@geneSets,
                      statistic = DE_genes_list_male$t,
                      use.ranks = TRUE,
                      design = design, 
                      contrast = contr[,"male"])
camera_female <- camera(y, index = go_gsea_L_male@geneSets, design = design, contrast = contr[,"female"])



camera_male$Description <- godata[["PATHID2NAME"]][rownames(camera_male)]
camera_female$Description <- godata[["PATHID2NAME"]][rownames(camera_female)]