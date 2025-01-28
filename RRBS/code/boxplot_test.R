treatment <- ifelse(grepl("_Mid", colnames(combat_M)), "IMZ", "Ctr")



df <- data.frame("treatment" = treatment, "M" = combat_M["Chr1:175672694-175672694",])
df <- data.frame("treatment" = treatment, "M" = combat_M["Chr3:151076448-151076448",])
df <- data.frame("treatment" = treatment, "M" = combat_M["Chr7:103403201-103403201",])


p <- ggplot(df, aes(x = treatment, y = M)) +
  # facet_grid(. ~ counts_b_DE$samples$sex, scales = "free_x", space = "free_x") + 
  theme(
    legend.position = "bottom", 
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    #plot.margin = unit(c(1,1,0,1), "mm")), # adjust to fit better with cowplt
    legend.key.height = unit(10, "mm")) + 
  labs(
    # fill = "Treatment",
    title = "Chr9:65728230-65728230",
    # subtitle = pos,
    # caption = geneinfo,
    y = "M Value",
    x = "Treatment") +
  # scale_fill_manual(values = cols) +
  stat_boxplot(
    geom = "errorbar", 
    width = 0.3, 
    position = position_dodge(width = 1)) +
  geom_boxplot(
    outlier.shape = NA, 
    coef = 0, 
    position = position_dodge(width = 1)) +
  geom_point(
    shape = 21, 
    size = 2.5,
    # position = position_jitterdodge(jitter.width = 0.2, jitter.height = 0, dodge.width = 1),
    # show.legend = FALSE
    )
    
  # ) +
  # scale_y_log10()
p
