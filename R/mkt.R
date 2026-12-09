# Standard McDonald-Kreitman test, omega (dN/dS) and group comparisons.
# Implemented directly so the maths is visible; results match the standard
# MKT definitions used by packages such as iMKT.

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
})

# alpha = 1 - (D0 * Pi) / (Di * P0); NI = (Pi / P0) / (Di / D0)
standard_mkt <- function(Pi, P0, Di, D0) {
  ok <- P0 > 0 & Di > 0 & D0 > 0
  p <- if (all(c(Pi, P0, Di, D0) >= 0) && (Pi + P0) > 0 && (Di + D0) > 0)
    fisher.test(matrix(c(Pi, P0, Di, D0), 2))$p.value else NA_real_
  tibble(alpha = if (ok) 1 - (D0 * Pi) / (Di * P0) else NA_real_,
         NI = if (ok) (Pi / P0) / (Di / D0) else NA_real_,
         fisher_p = p)
}

# Per gene and population: MKT, divergence-based omega, BH-adjusted p-values
gene_level_mkt <- function(genes) {
  genes |>
    mutate(
      Ka = Di / mi, Ks = D0 / m0,
      omega = if_else(Ks > 0, Ka / Ks, NA_real_),
      mkt = pmap(list(Pi, P0, Di, D0), standard_mkt)
    ) |>
    tidyr::unnest(mkt) |>
    group_by(pop) |>
    mutate(fisher_p_bh = p.adjust(fisher_p, method = "BH")) |>
    ungroup()
}

# Pooled MKT for a gene set (sum counts across genes), with bootstrap CI
pooled_alpha <- function(df, n_boot = 1000) {
  calc <- function(d) 1 - (sum(d$D0) * sum(d$Pi)) / (sum(d$Di) * sum(d$P0))
  boots <- replicate(n_boot, calc(df[sample(nrow(df), replace = TRUE), ]))
  tibble(n_genes = nrow(df), alpha = calc(df),
         ci_low = quantile(boots, 0.025), ci_high = quantile(boots, 0.975))
}

# Tissue-specific (tau >= cutoff) versus the rest of the genome, per population
compare_groups <- function(mkt, tau_cutoff = 0.8, n_boot = 1000) {
  mkt <- mkt |> mutate(group = if_else(tau >= tau_cutoff, "tissue-specific", "genome rest"))

  pooled <- mkt |>
    group_by(pop, group) |>
    group_modify(\(d, k) pooled_alpha(d, n_boot)) |>
    ungroup()

  omega_tests <- mkt |>
    group_by(pop) |>
    summarise(
      median_omega_specific = median(omega[group == "tissue-specific"], na.rm = TRUE),
      median_omega_rest = median(omega[group == "genome rest"], na.rm = TRUE),
      wilcox_p = wilcox.test(omega ~ group)$p.value,
      .groups = "drop"
    ) |>
    mutate(wilcox_p_bh = p.adjust(wilcox_p, method = "BH"))

  list(data = mkt, pooled = pooled, omega_tests = omega_tests)
}
