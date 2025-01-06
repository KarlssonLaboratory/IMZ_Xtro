
fast_cor_hmisc <- function (totu, totu2 = NULL, method = c("pearson", "spearman")) 
{
  method <- match.arg(method, c("pearson", "spearman"))
  totu <- as.matrix(totu)
  if (!is.null(totu2)) {
    totu2 <- as.matrix(totu2)
    hmisc <- Hmisc::rcorr(totu, totu2, type = method)
    r <- hmisc$r[colnames(totu), colnames(totu2)]
    p <- hmisc$P[colnames(totu), colnames(totu2)]
  }
  else {
    r <- stats::cor(totu, method = method)
    p <- r
    p[p != 0] <- 0
    r_tri <- r[upper.tri(r)]
    df <- dim(totu)[1] - 2
    t <- r_tri * sqrt(df/(1 - r_tri^2))
    p[upper.tri(p)] <- -2 * expm1(stats::pt(abs(t), df, 
                                            log.p = TRUE))
    p <- p + t(p)
  }
  return(list(r = r, p.value = p))
}

c_net_calculate_hmisc <- function (totu, totu2 = NULL, method = "spearman", filename = FALSE, 
          p.adjust.method = NULL, p.adjust.mode = "all", threads = 1, 
          verbose = TRUE) 
{
  if (!is.null(totu2)) {
    tls <- check_tabs(totu, totu2)
    totu <- tls[[1]]
    totu2 <- tls[[2]]
  }
  else {
    totu <- check_tabs(totu)
  }
  if (method %in% c("spearman", "pearson")) {
    corr <- fast_cor_hmisc(totu, totu2, method = method)
  }
  else if (method == "sparcc") {
    if (!is.null(totu2)) 
      warning("sparcc only take the totu, ignore the totu2.")
    message("sparcc is not supported on CRAN version. Please install `zdk123/SpiecEasi` from github and use the function `sparcc`.")
  }
  else if (method %in% c("manhattan", "euclidean", "canberra", 
                         "bray", "kulczynski", "gower", "morisita", "horn", "mountford", 
                         "jaccard", "raup", "binomial", "chao", "altGower", "cao", 
                         "mahalanobis", "clark", "chisq", "chord", "hellinger", 
                         "aitchison", "robust.aitchison")) {
    if (!is.null(totu2)) 
      warning("distance only take the totu, ignore the totu2.")
    corr <- cal_sim(totu, method = method)
  }
  else {
    stop("method should be one of 'spearman', 'pearson', 'sparcc', or distance index from vegan.")
  }
  if (!is.null(p.adjust.method)) {
    p.adjust <- p.adjust.table(corr$p.value, p.adjust.method)
    res <- list(r = corr$r, p.value = corr$p.value, p.adjust = p.adjust)
  }
  else {
    res <- list(r = corr$r, p.value = corr$p.value)
  }
  class(res) <- "corr"
  if (is.logical(filename)) {
    if (filename) 
      filename <- paste0("c_net_", date())
  }
  if (is.character(filename)) {
    saveRDS(res, file = paste0(filename, ".corr"))
  }
  return(res)
}
