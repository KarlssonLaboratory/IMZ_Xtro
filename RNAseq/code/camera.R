godata <- clusterProfiler:::get_GO_data(org.xenTro.eg.db, ont = "ALL", keytype = "ENSEMBL") |> as.list()
KEGG_DATA <- clusterProfiler:::prepare_KEGG("xtr", "KEGG", "kegg") |> as.list() 

camera_male <- limma::camera(v, index = godata$PATHID2EXTID,
                      use.ranks = TRUE,
                      design = design, 
                      contrast = contr[,"male"])

camera_female <- limma::camera(v, 
                               index = godata$PATHID2EXTID, 
                               design = design, 
                               contrast = contr[,"female"],
                               statistic = DE_genes_list_female$t,
                               use.ranks = TRUE,
                               )

mstat <- DE_genes_list_male$t
names(mstat) <- rownames(DE_genes_list_male)

camera_male <- limma::cameraPR(index = godata$PATHID2EXTID,
                             statistic = mstat,
                             use.ranks = FALSE,
                             inter.gene.cor=0.01)

camera_male$Description <- godata[["PATHID2NAME"]][rownames(camera_male)]
camera_female$Description <- godata[["PATHID2NAME"]][rownames(camera_female)]
