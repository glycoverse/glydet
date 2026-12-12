test_var_info <- function(exp) {
  row_data <- SummarizedExperiment::rowData(exp)
  tibble::as_tibble(as.list(row_data), .name_repair = "minimal") |>
    tibble::add_column(variable = rownames(exp), .before = 1)
}
