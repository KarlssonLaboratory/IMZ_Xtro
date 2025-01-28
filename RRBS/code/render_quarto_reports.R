if (!require("tidyverse", quietly = TRUE)) {
  install.packages("tidyverse")
}

if (!require("here", quietly = TRUE)) {
  install.packages("here")
}


render_reports <- function(meth_cut, min_n, group, analysis, tiling_window = "", tiling_step = ""){
  
  # Section 1: Create copies of main layout .qmd file
  # 1.a Create new names for .qmd copies by appending the species name to the
  # layout file name.
  file_in <- here::here(str_c("RRBS/reports/report_IMZ_meth_cut_", meth_cut, "_min_", min_n, "_", group, "_", analysis, tiling_window, "_", tiling_step, ".qmd"))
  
  # 1.b Create copies of the layout files using the modified file names
  file.copy(
    from = here::here("RRBS/quarto/report.qmd"),
    to = file_in,
    overwrite = TRUE
  )
  
  output <- str_c("report_IMZ_meth_cut_", meth_cut, "_min_", min_n, "_", group, "_", analysis, tiling_window, "_", tiling_step, ".html")
  
  assign("output", output, envir = .GlobalEnv)
  
  # Section 2: Render reports using .qmd copies.
  quarto::quarto_render(
    input = file_in,
    execute_params = list(meth_cut = meth_cut,
                          group = group,
                          min_n = min_n,
                          analysis = analysis,
                          tiling_window = tiling_window,
                          tiling_step = tiling_step),
    execute_dir = here::here(),
    output_file = output
  )

}


# data frame with params
# df <- data.frame(
#   meth_cut = c(10, 10, 10, 10),
#   min_n = c(5),
#   group = c("male", "male", "female", "female"),
#   analysis = c("tiles", "CpGs", "tiles", "CpGs"),
#   tiling_window = c(100, "", 100, ""),
#   tiling_step = c(100, "", 100, "")
# )
# 
# df <- data.frame(
#   meth_cut = c(10, 10),
#   group = c("male", "female"),
#   analysis = c("promoter", "promoter"),
#   tiling_window = c("", ""),
#   tiling_step = c("", "")
# )

# df <- data.frame(
#   meth_cut = c(10, 10, 10, 10),
#   min_n = c(4, 4, 4, 4),
#   group = c("male", "male", "female", "female"),
#   analysis = c("CpGs", "tiles", "CpGs", "tiles"),
#   tiling_window = c("", 100, "", 100),
#   tiling_step = c("", 100, "", 100)
# )

df <- data.frame(
  meth_cut = c(10, 10),
  min_n = c(6, 5),
  group = c("male", "female"),
  analysis = c("CpGs", "CpGs"),
  tiling_window = c("", ""),
  tiling_step = c("", "")
)

df <- data.frame(
  meth_cut = c(10),
  min_n = c(NA),
  group = c("female"),
  analysis = c("CpGs"),
  tiling_window = c(""),
  tiling_step = c("")
)

# df <- data.frame(
#   meth_cut = c(10, 10),
#   min_n = c(4, 5),
#   group = c("male", "female"),
#   analysis = c("CpGs", "CpGs"),
#   tiling_window = c("", ""),
#   tiling_step = c("", "")
# )

# df <- data.frame(
#   meth_cut = c(10),
#   min_n = c(4),
#   group = c("female"),
#   analysis = c("tiles"),
#   tiling_window = 100,
#   tiling_step = 100
# )
# 
# df <- data.frame(
#   meth_cut = c(10),
#   min_n = c(10),
#   group = c("all"),
#   analysis = c("tiles"),
#   tiling_window = 100,
#   tiling_step = 100
# )


for (i in 1:nrow(df)) {
  meth_cut <- df[i, "meth_cut"]
  group <- df[i, "group"]
  min_n <- if (!is.na(df[i, "min_n"])) {df[i, "min_n"]} else {NULL}
  analysis <- df[i, "analysis"]
  tiling_window <- df[i, "tiling_window"]
  tiling_step <- df[i, "tiling_step"]
  
  
  render_reports(meth_cut = df[i, "meth_cut"],
                 min_n = min_n,
                 group = df[i, "group"],
                 analysis = df[i, "analysis"],
                 tiling_window = if (df[i, "tiling_window"] == ""){
                   df[i, "tiling_window"]
                 } else {
                   as.numeric(df[i, "tiling_window"])
                 } ,
                 tiling_step = if (df[i, "tiling_step"] == ""){
                   df[i, "tiling_step"]
                 } else {
                   as.numeric(df[i, "tiling_step"])
                 })
  

  
  
  
  file.copy(from = here::here(output),
            to = here::here(str_c("RRBS/reports/", output)))
  
  file.remove(from = here::here(output))
  }
