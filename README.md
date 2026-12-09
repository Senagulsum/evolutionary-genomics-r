# evolutionary-genomics-r

Statistical workflow in R for testing **adaptive protein evolution in tissue-specific genes** with the **McDonald–Kreitman test (MKT)** and divergence-based **dN/dS (ω)**.

**[View the rendered HTML report](https://Senagulsum.github.io/evolutionary-genomics-r/)** · [source](analysis/report.Rmd)

> **Data notice:** the gene table is **simulated** by [`data-raw/simulate_genes.R`](data-raw/simulate_genes.R). Gene names, populations and counts are synthetic.

## Methods

| Step | Code |
|---|---|
| Per-gene polymorphism (Pi, P0) and divergence (Di, D0) counts with site numbers (mi, m0) across three populations; tissue-specificity score **τ** and top tissue | `data-raw/simulate_genes.R` |
| Standard MKT per gene: α = 1 − (D0·Pi)/(Di·P0), neutrality index, Fisher's exact test, Benjamini–Hochberg within population | `standard_mkt()`, `gene_level_mkt()` |
| ω = Ka/Ks with Ka = Di/mi and Ks = D0/m0 | `gene_level_mkt()` |
| Pooled α for gene sets with gene-level bootstrap 95% CIs | `pooled_alpha()` |
| Tissue-specific (τ ≥ 0.8) vs the rest of the genome: pooled α and Wilcoxon test on ω (BH-corrected across populations) | `compare_groups()` |
| Pooled α by tissue of highest expression | report |

The MKT is written out directly so the arithmetic is visible. It uses the same standard-MKT definitions as packages such as [`iMKT`](https://github.com/BGD-UAB/iMKT), which you can use on real data, for example PopHuman-derived counts.

## Reproduce

```r
install.packages(c("dplyr", "tidyr", "purrr", "readr", "ggplot2", "rmarkdown", "knitr"))
```

```bash
Rscript run_all.R
```

Tested with R 4.6.1.

## Repository layout

```
R/            core functions only (mkt.R), no data generation
data-raw/     simulate_genes.R: script that generates the synthetic inputs
data/         generated inputs (simulated_sample.csv); replace with your own files in the same format
analysis/     report.Rmd: the analysis, reading only from data/
docs/         index.html: rendered report, served by GitHub Pages
run_all.R     regenerates data/ and renders docs/index.html
```

To run the pipeline on real data, keep `R/` and `analysis/`, skip `data-raw/`, and place your files in `data/`.

## License

MIT, see [LICENSE](LICENSE).
