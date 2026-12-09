# Regenerate the simulated gene table and render the HTML report.
# Run from the repository root: Rscript run_all.R

source("data-raw/simulate_genes.R")
dir.create("data", showWarnings = FALSE)
readr::write_csv(simulate_genes(), "data/simulated_sample.csv")

rmarkdown::render("analysis/report.Rmd", output_file = "index.html",
                  output_dir = "docs", knit_root_dir = getwd(), quiet = TRUE)
message("Report written to docs/index.html")
