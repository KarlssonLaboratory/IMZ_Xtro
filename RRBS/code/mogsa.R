if (!require("mogsa", quietly = TRUE)) {
  BiocManager::install("mogsa")
  }


library(gplots) # used for visulizing heatmap
# loading gene expression data and supplementary data
data(NCI60_4array_supdata)
data(NCI60_4arrays)

sapply(NCI60_4arrays, dim) # check dimensions of expression data

sapply(NCI60_4array_supdata, dim) # check dimensions of supplementary data

# check if the gene expression data and annotation data are mathced in the same order
identical(names(NCI60_4arrays), names(NCI60_4array_supdata))

head(rownames(NCI60_4arrays$agilent)) # the type of gene IDs

dataColNames <- lapply(NCI60_4arrays, colnames)
supColNames <- lapply(NCI60_4arrays, colnames)
identical(dataColNames, supColNames)

# define cancer type
cancerType <- as.factor(substr(colnames(NCI60_4arrays$agilent), 1, 2))
# define color code to distinguish cancer types
colcode <- cancerType
levels(colcode) <- c("black", "red", "green", "blue",
                     "cyan", "brown", "pink", "gray", "orange")
colcode <- as.character(colcode)

mgsa1 <- mogsa(x = NCI60_4arrays, sup=NCI60_4array_supdata, nf=3,
               proc.row = "center_ssq1", w.data = "inertia", statis = TRUE)
