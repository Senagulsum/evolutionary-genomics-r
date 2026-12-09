# Simulate per-gene polymorphism and divergence counts for a McDonald-Kreitman
# analysis of tissue-specific versus broadly expressed genes.
#
# Columns follow the usual MKT inputs:
#   Pi, P0  non-synonymous / synonymous polymorphisms
#   Di, D0  non-synonymous / synonymous fixed differences (divergence)
#   mi, m0  number of non-synonymous / synonymous sites
# Genes with high tissue specificity (tau) are given extra adaptive
# non-synonymous divergence. All values are synthetic.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
})

simulate_genes <- function(n_genes = 1500, populations = c("popA", "popB", "popC"),
                           seed = 11) {
  set.seed(seed)
  tissues <- c("testis", "epididymis", "brain", "liver", "muscle", "skin")

  genes <- tibble(
    gene = sprintf("GENE%04d", seq_len(n_genes)),
    tau = rbeta(n_genes, 1.6, 1.4),
    top_tissue = sample(tissues, n_genes, replace = TRUE,
                        prob = c(0.25, 0.10, 0.2, 0.15, 0.15, 0.15)),
    length_codons = round(rlnorm(n_genes, log(450), 0.5)),
    constraint = rbeta(n_genes, 2, 6)   # fraction of nonsyn mutations that are neutral
  ) |>
    mutate(mi = round(length_codons * 3 * 0.75),
           m0 = round(length_codons * 3 * 0.25),
           # adaptive fraction rises with tissue specificity, most in reproductive tissues
           alpha_true = pmin(0.8, 0.05 + 0.45 * pmax(0, tau - 0.5) *
                               ifelse(top_tissue %in% c("testis", "epididymis"), 1.8, 1)))

  theta <- 0.004; div <- 0.012
  tidyr::expand_grid(genes, pop = populations) |>
    mutate(
      pop_scale = c(popA = 1.3, popB = 1.0, popC = 0.9)[pop],
      P0 = rpois(n(), m0 * theta * pop_scale),
      Pi = rpois(n(), mi * theta * pop_scale * constraint),
      D0 = rpois(n(), m0 * div),
      Di_neutral = mi * div * constraint,
      Di = rpois(n(), Di_neutral / (1 - alpha_true))
    ) |>
    select(gene, pop, tau, top_tissue, Pi, P0, Di, D0, mi, m0)
}

if (sys.nframe() == 0) {
  dir.create("data", showWarnings = FALSE)
  write_csv(simulate_genes(), "data/simulated_sample.csv")
  message("Wrote data/simulated_sample.csv")
}
