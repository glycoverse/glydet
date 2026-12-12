test_that("get_meta_properties works with default meta-property functions", {
  glycans <- c(
    "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
    "Fuc(a1-3)GlcNAc(b1-2)Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-",
    "GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-"
  )
  result <- get_meta_properties(glycans)
  expected <- tibble::tibble(
    Tp = factor(
      c("paucimannose", "complex", "hybrid"),
      levels = c("paucimannose", "hybrid", "highmannose", "complex")
    ),
    B = c(FALSE, FALSE, FALSE),
    nA = c(0L, 2L, 1L),
    nF = c(0L, 1L, 0L),
    nFc = c(0L, 0L, 0L),
    nFa = c(0L, 1L, 0L),
    nG = c(0L, 0L, 0L),
    nGt = c(0L, 0L, 0L),
    nS = c(0L, 0L, 0L),
    nM = c(3L, 3L, 3L)
  )
  expect_equal(result, expected)
})

test_that("get_meta_properties works with custom meta-property functions", {
  glycans <- c(
    "Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(b1-",
    "Fuc(a1-3)GlcNAc(b1-2)Man(a1-3)[GlcNAc(b1-2)Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-",
    "GlcNAc(b1-2)Man(a1-3)[Man(a1-6)]Man(b1-4)GlcNAc(b1-4)GlcNAc(?1-"
  )
  result <- get_meta_properties(
    glycans,
    list(
      nN = ~ glyrepr::count_mono(.x, "HexNAc"),
      nH = ~ glyrepr::count_mono(.x, "Hex")
    )
  )
  expected <- tibble::tibble(
    nN = c(2L, 4L, 3L),
    nH = c(3L, 3L, 3L)
  )
  expect_equal(result, expected)
})

test_that("add_meta_properties works with default meta-property functions", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10)
  exp <- add_meta_properties(exp)
  expect_true(all(
    c("Tp", "B", "nA", "nFc", "nFa", "nG", "nGt", "nS", "nM") %in%
      colnames(test_var_info(exp))
  ))
})

test_that("add_meta_properties works with custom meta-property functions", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10)
  exp <- add_meta_properties(
    exp,
    list(
      nN = ~ glyrepr::count_mono(.x, "HexNAc"),
      nH = ~ glyrepr::count_mono(.x, "Hex")
    )
  )
  expect_true(all(c("nN", "nH") %in% colnames(test_var_info(exp))))
})

test_that("add_meta_properties works with custom struc_col", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10) |>
    glyexp::rename_row(struc = glycan_structure)
  exp <- add_meta_properties(exp, struc_col = "struc")
  expect_true(all(
    c("Tp", "B", "nA", "nFc", "nFa", "nG", "nGt", "nS", "nM") %in%
      colnames(test_var_info(exp))
  ))
})

test_that("add_meta_properties throws error if struc_col not found", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10)
  expect_error(
    add_meta_properties(exp, struc_col = "struc"),
    "Variable information must contain the following columns: struc."
  )
})

test_that("add_meta_properties throws error if existing columns are the same as the new meta-property names", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10) |>
    glyexp::mutate_row(Tp = "complex")
  expect_error(
    add_meta_properties(exp, overwrite = FALSE),
    "Variable information tibble must not contain columns with the same names as the meta-properties."
  )
})

test_that("add_meta_properties works with overwrite = TRUE", {
  exp <- glyexp::real_experiment |>
    glyexp::slice_head_row(n = 10) |>
    glyexp::mutate_row(Tp = "complex")
  exp <- add_meta_properties(exp, overwrite = TRUE)
  expect_true(all(
    c("Tp", "B", "nA", "nFc", "nFa", "nG", "nGt", "nS", "nM") %in%
      colnames(test_var_info(exp))
  ))
})
