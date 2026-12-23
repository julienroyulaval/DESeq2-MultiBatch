# Renders every guide into docs/ and draws the README figures.
# Run from the top folder:  Rscript analysis/build_guides.R
# Needs DESeq2, limma, sva, ggplot2, patchwork, knitr, rmarkdown and pandoc.
for (page in c("data_creation", "1_batch_correction", "2_contrasts", "3_complex_design")) {
  rmarkdown::render(file.path("analysis", paste0(page, ".Rmd")),
                    output_dir = "docs", envir = new.env(), quiet = TRUE)
  message("docs/", page, ".html")
}
source("analysis/figures.R")
