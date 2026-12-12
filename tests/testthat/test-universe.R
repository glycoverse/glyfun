.mock_glystats_res <- function(
  protein_col = TRUE,
  exp_type = "glycoproteomics"
) {
  tidy_result <- tibble::tibble(
    variable = c("var1", "var2", "var3", "var4", "var5"),
    p_val = rep(0.001, 5),
    p_adj = rep(0.001, 5),
    log2fc = c(2.5, 3.0, 1.5, 2.0, 2.2),
    estimate = rep(1, 5)
  )
  if (protein_col) {
    tidy_result$protein <- c("P01308", "P04637", "P42345", "P00533", "P42336")
  }

  raw_result <- list()
  meta_data <- list(exp_type = exp_type, glycan_type = "N")

  structure(
    list(
      tidy_result = tidy_result,
      raw_result = raw_result,
      meta_data = meta_data
    ),
    class = c("glystats_ttest_res", "glystats_res")
  )
}

.mock_glycoproteomic_se <- function() {
  row_data <- S4Vectors::DataFrame(
    protein = c("P01308", "P04637", "P42345", "P00533", "P42336"),
    protein_site = seq_len(5),
    glycan_composition = glyrepr::glycan_composition(
      c(Hex = 1, HexNAc = 1),
      c(Hex = 1, HexNAc = 1),
      c(Hex = 1, HexNAc = 1),
      c(Hex = 1, HexNAc = 1),
      c(Hex = 1, HexNAc = 1)
    )
  )
  glyexp::GlycoproteomicSE(
    matrix(runif(10), nrow = 5, ncol = 2),
    rowData = row_data,
    metadata = list(glycan_type = "N")
  )
}


# Happy path tests ----

test_that("detected_universe returns proteins from GlycoproteomicSE", {
  exp <- .mock_glycoproteomic_se()
  result <- detected_universe(exp)
  expect_equal(result, c("P01308", "P04637", "P42345", "P00533", "P42336"))
})


test_that("detected_universe returns proteins from glystats_res", {
  res <- .mock_glystats_res()
  result <- detected_universe(res)
  expect_equal(result, c("P01308", "P04637", "P42345", "P00533", "P42336"))
})


test_that("detected_universe works with traitproteomics glystats_res", {
  res <- .mock_glystats_res(exp_type = "traitproteomics")
  result <- detected_universe(res)
  expect_equal(result, c("P01308", "P04637", "P42345", "P00533", "P42336"))
})


# Error handling tests ----

test_that("detected_universe errors on glystats_res without protein column", {
  res <- .mock_glystats_res(protein_col = FALSE)
  expect_error(
    detected_universe(res),
    "There must be a"
  )
})


test_that("detected_universe errors on glystats_res with invalid exp_type", {
  res <- .mock_glystats_res(exp_type = "glycomics")
  expect_error(
    detected_universe(res),
    "Experiment type must be"
  )
})


test_that("detected_universe errors on glystats_res with NULL meta_data", {
  res <- .mock_glystats_res()
  res$meta_data <- NULL
  expect_error(
    detected_universe(res),
    "Cannot decide"
  )
})


test_that("detected_universe reads proteins from native glystats results", {
  gp <- glyexp::filter_col(glyexp::real_experiment, group %in% c("C", "H"))
  gp <- gp[stats::complete.cases(SummarizedExperiment::assay(gp)), ]
  gp <- gp[seq_len(5), ]
  S4Vectors::metadata(gp)$exp_type <- NULL

  result <- suppressMessages(glystats::gly_ttest(gp))
  expect_null(result$meta_data$exp_type)
  expect_identical(
    detected_universe(result),
    SummarizedExperiment::rowData(gp)$protein
  )

  no_info <- suppressMessages(glystats::gly_ttest(gp, add_info = FALSE))
  expect_error(detected_universe(no_info), "protein")
})


test_that("detected_universe rejects untyped protein lists", {
  expect_error(
    detected_universe(list(protein = "P01308")),
    "no applicable method"
  )
})
