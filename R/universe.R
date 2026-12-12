#' Helper function to prepare the `universe` parameter
#'
#' This function extracts all detected proteins in a
#' [glyexp::GlycoproteomicSE()] or a `glystats` result.
#' It can be readily passed to the `universe` parameter of all `glyfun` functions.
#'
#' @param x A [glyexp::GlycoproteomicSE()] or a `glystats` result with a
#'   `protein` column. If the result specifies an `exp_type`, it must be
#'   `"glycoproteomics"` or `"traitproteomics"`.
#' @returns A character vector of protein UniProt IDs.
#' @examples
#' library(glyexp)
#' gp_se <- real_experiment
#' universe <- detected_universe(gp_se)
#' length(universe)
#' universe[1:5]
#' @export
detected_universe <- function(x) {
  UseMethod("detected_universe")
}

#' @export
#' @importFrom SummarizedExperiment rowData
detected_universe.GlycoproteomicSE <- function(x) {
  row_data <- SummarizedExperiment::rowData(x)
  if (!"protein" %in% colnames(row_data)) {
    cli::cli_abort(c(
      "There must be a {.field protein} column in the {.field rowData} of the GlycoproteomicSE object.",
      "i" = "Did you accidentally remove the {.field protein} column?"
    ))
  }
  row_data$protein
}

#' @export
detected_universe.glystats_res <- function(x) {
  .check_universe_meta_data(x$meta_data)
  if (!"protein" %in% colnames(x$tidy_result)) {
    cli::cli_abort(c(
      "There must be a {.field protein} column in the {.field tidy_result} of the glystats result.",
      "i" = "Did you accidentally set `add_info = FALSE` when calling the {.pkg glystats} function?"
    ))
  }
  x$tidy_result$protein
}

#' Check the meta-data of input for `detected_universe()`
#' @param meta The meta data.
#' @noRd
.check_universe_meta_data <- function(meta) {
  if (is.null(meta)) {
    # The only reason for this case is that the user is using
    # a glystats version before 0.8.0.
    cli::cli_abort(c(
      "Cannot decide experiment type because a {.field meta_data} field is missing.",
      "i" = "You might need to update {.pkg glystats} to the latest version.",
      "i" = "Current {.pkg glystats} version: {.val {(.get_glystats_version())}}"
    ))
  }

  # Native GlycoproteomicSE results can carry protein annotations without
  # duplicating the container type in metadata.
  exp_type <- meta[["exp_type"]]
  if (is.null(exp_type)) {
    return(invisible(NULL))
  }
  if (!exp_type %in% c("glycoproteomics", "traitproteomics")) {
    cli::cli_abort(c(
      "Experiment type must be one of {.val glycoproteomics} or {.val traitproteomics}",
      "x" = "Got: {.val {exp_type}}"
    ))
  }
}

.get_glystats_version <- function() {
  tryCatch(
    utils::packageVersion("glystats"),
    error = function(e) NULL
  )
}
