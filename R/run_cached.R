run_cached <- function(expr) {

  run_everything <- isTRUE(as.logical(toupper(
    Sys.getenv("PEMA_RUN_EVERYTHING", "false")
  )))

  expr <- substitute(expr)

  # Identify the Rmd being rendered
  input <- knitr::current_input(dir = TRUE)

  if (is.null(input) || !nzchar(input)) {
    stop("run_cached() must be called while rendering an Rmd file.",
         call. = FALSE)
  }

  # Identify the cache directory specific to the Rmd
  cache_dir <- file.path(
    dirname(input),
    paste0("cache_", tools::file_path_sans_ext(basename(input)))
  )

  # Get current chunk label
  label <- knitr::opts_current$get("label")

  if (is.null(label) || !nzchar(label)) {
    stop("run_cached() must be called inside a labeled R Markdown chunk.",
         call. = FALSE)
  }

  path <- file.path(cache_dir, paste0(label, ".rds"))

  if (run_everything) {

    # Create cache directory if needed
    if (!dir.exists(cache_dir)) {
      dir.create(
        cache_dir,
        recursive = TRUE,
        showWarnings = FALSE
      )
    }

    # Evaluate expression and cache result
    result <- eval(expr, envir = parent.frame())
    saveRDS(result, path)

  } else {

    # Read-only operation during ordinary vignette builds
    if (!file.exists(path)) {
      stop("Cached result not found: ", path, call. = FALSE)
    }

    result <- readRDS(path)
  }

  result
}
