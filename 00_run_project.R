#run this from the folder containing the numbered files
run_project <- function(refit = FALSE) {
  source("05_analyze_tumor_genes.R", local = TRUE)

  if (refit) {
    source("00_requirements.R", local = TRUE)
    source("01_prepare_tumor_data.R", local = TRUE)
    prepare_tumor_data()

    source("02_simulate_farmtest_pilot.R", local = TRUE)
    run_pilot_simulation()

    source("03_simulate_farmtest_gene_means.R", local = TRUE)
    run_gene_mean_simulation()

    source("04_simulate_loading_spaces.R", local = TRUE)
    run_loading_space_simulation()

    run_er_gene_tests()

    source("06_analyze_tumor_structure.R", local = TRUE)
    run_tumor_structure_analysis()
  }

  #make figure 8 and its table from the saved tests
  genes <- readRDS("results/er_gene_tests.rds")
  er <- summarize_er_tests(genes)
  write.csv(er$gene_lists, "results/gene_overlap.csv", row.names = FALSE)
  ggplot2::ggsave("results/figure_08_gene_agreement.png", plot_er_agreement(er$agreement),
                  width = 7.3, height = 2.45, dpi = 300, bg = "white")
  message("saved figure 8 and gene_overlap.csv in results/")

  rmarkdown::render("FinalReport.Rmd", envir = new.env(), quiet = TRUE)
  message("created FinalReport.pdf")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 0L && !identical(args, "--refit")) {
    stop("use Rscript 00_run_project.R or Rscript 00_run_project.R --refit")
  }
  run_project(refit = identical(args, "--refit"))
}
