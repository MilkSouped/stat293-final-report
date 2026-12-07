# STAT 293 joint project

- [00_run_project.R](00_run_project.R) runs the analysis and builds the report.
- [01_prepare_tumor_data.R](01_prepare_tumor_data.R) selects 1,000 genes from the GSE7390 tumor data.
- [02_simulate_farmtest_pilot.R](02_simulate_farmtest_pilot.R) runs the 80-gene pilot simulation.
- [03_simulate_farmtest_gene_means.R](03_simulate_farmtest_gene_means.R) compares Welch + BH, FarmTest, and FarmTest + BH on 500 simulated genes.
- [04_simulate_loading_spaces.R](04_simulate_loading_spaces.R) tests whether two simulated groups share the same factor directions.
- [05_analyze_tumor_genes.R](05_analyze_tumor_genes.R) tests which genes differ in mean expression between ER+ and ER− tumors.
- [06_analyze_tumor_structure.R](06_analyze_tumor_structure.R) uses PCA and compares factor directions in the two tumor groups.
- [loading_space_wald.R](loading_space_wald.R) defines the Wald test used in steps 04 and 06.
- [joint_report.pdf](joint_report.pdf) contains the report, figures, and tables.

## How to run

Set this folder as your working directory in RStudio. To rerun everything and build `joint_report.pdf`, run

```r
source("00_run_project.R")
run_project(refit = TRUE)
```
