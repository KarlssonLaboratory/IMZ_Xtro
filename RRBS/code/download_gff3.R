library(jsonlite)
library(R.utils)

# Get the latest Ensembl release version
latest_release <- fromJSON('http://rest.ensembl.org/info/software?content-type=application/json')$release

# Define the file paths
gff_file <- paste0("./annotations/Xenopus_tropicalis.UCB_Xtro_10.0.", latest_release, ".gff3.gz")

# Function to download a file if it does not exist
download_if_not_exists <- function(url, file_path) {
  dir_path <- dirname(file_path)
  
  if (!file.exists(file_path)) {
    message("File ", file_path, " does not exist. Downloading... ENSEMBL version ", latest_release)
    dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
    download.file(url, file_path, method = "auto")
  } else {
    message("File ", file_path, " already exists. Skipping download.")
  }
}

# URLs for the files to download
gff_url <- paste0("ftp://ftp.ensembl.org/pub/release-", latest_release, "/gff3/xenopus_tropicalis/Xenopus_tropicalis.UCB_Xtro_10.0.", latest_release, ".gff3.gz")

# Download the files if they do not exist
download_if_not_exists(gff_url, gff_file)

             
