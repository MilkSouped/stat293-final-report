# STAT 293 final project

Ethan Chan and Walter Navarro

[Report](FinalReport.pdf) · [R Markdown](FinalReport.Rmd) · [Presentation](STAT_293.pdf)

## Files

- `00_requirements.R` loads the packages for the full analysis.
- `00_run_project.R` runs the project and builds the report.
- `01_prepare_tumor_data.R` selects 1,000 genes from GSE7390.
- `02_simulate_farmtest_pilot.R` simulates 80 genes with three factors (100 repeats).
- `03_simulate_farmtest_gene_means.R` compares Welch + BH, FarmTest and FarmTest + BH on 500 genes (1,000 repeats).
- `04_simulate_loading_spaces.R` tests whether two groups share the same loading space (100 repeats per setting).
- `05_analyze_tumor_genes.R` compares the ER groups' gene means and draws Figure 8.
- `06_analyze_tumor_structure.R` runs PCA and compares the groups' loading spaces.
- `loading_space_wald.R` defines the Wald test used in steps 04 and 06.
- `data/` contains the tumor data, gene mapping, sample selections and folds.
- `packages/` contains the FarmTest 2.2.0 source. `results/` contains the saved analyses and simulation summaries.
- `FinalReport.Rmd` builds all tables and figures from these files.

## How to run

Open RStudio and set the working directory to this folder. We used R 4.4.3. To rebuild the report from saved results, install these packages once.

```r
install.packages(c("dplyr", "ggplot2", "knitr", "rmarkdown", "scales", "tidyr", "withr"))
```

If you don't have LaTeX, run `install.packages("tinytex")` and then `tinytex::install_tinytex()`.

```r
source("00_run_project.R")
run_project()
```

This creates `FinalReport.pdf` and saves Figure 8 and its overlap table in `results/`.

## Rerun all analyses

For a full rerun, install the remaining packages and the included FarmTest version. Compiling it requires C++ build tools such as Rtools on Windows. Run these commands after sourcing `00_run_project.R` above.

```r
install.packages(c("aod", "digest", "fs", "Rcpp", "RcppArmadillo"))
install.packages("packages/FarmTest_2.2.0.tar.gz", repos = NULL, type = "source")
run_project(refit = TRUE)
```

The full run creates `inputs/` and updates `results/`. The simulation settings and seeds are in scripts 02 through 04. Step 03 reuses completed repeats in `results/checkpoints/` when the settings match.
