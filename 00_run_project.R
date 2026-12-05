#run this from the folder containing the numbered files
run_project <- function(refit = FALSE) {
  if (refit) {
    source("01_prepare_tumor_data.R", local = TRUE)
    prepare_tumor_data()

    source("02_simulate_farmtest_pilot.R", local = TRUE)
    run_pilot_simulation()

    source("03_simulate_farmtest_gene_means.R", local = TRUE)
    run_gene_mean_simulation()

    source("04_simulate_loading_spaces.R", local = TRUE)
    run_loading_space_simulation()

    source("05_analyze_tumor_genes.R", local = TRUE)
    run_er_gene_tests()

    source("06_analyze_tumor_structure.R", local = TRUE)
    run_tumor_structure_analysis()
  }

  rmarkdown::render("joint_report.Rmd", output_format = "pdf_document", envir = new.env(),
                    quiet = TRUE)
  message("created joint_report.pdf")
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 0L && !identical(args, "--refit")) {
    stop("use Rscript 00_run_project.R or Rscript 00_run_project.R --refit")
  }
  run_project(refit = identical(args, "--refit"))
}
