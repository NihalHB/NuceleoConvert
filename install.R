pkgs <- c("shiny","bslib","ggplot2","DT","stringi","digest","jsonlite","zip","htmltools",
          "svglite","testthat","withr","BiocManager","ragg")
missing <- setdiff(pkgs,rownames(installed.packages()))
if(length(missing)) install.packages(missing,repos="https://cloud.r-project.org")
if(!requireNamespace("Biostrings",quietly=TRUE))
  BiocManager::install("Biostrings",ask=FALSE,update=FALSE)
