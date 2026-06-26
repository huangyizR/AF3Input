#' Prepare an AlphaFold 3 home directory
#'
#' @param af_home Path to the AlphaFold home directory. If omitted, the
#'   `AF_HOME` environment variable is used.
#' @param create_dirs Whether to create `af_input` and `af_output`.
#' @param set_env Whether to set `Sys.setenv(AF_HOME = af_home)` for the
#'   current R session and child processes launched from it.
#' @param input_dir Name of the input subdirectory.
#' @param output_dir Name of the output subdirectory.
#'
#' @return A named list with `af_home`, `af_input`, `af_output`, and
#'   `export_command`.
#'
#' @examples
#' home <- file.path(tempdir(), "alphafold")
#' paths <- prepare_af3_home(home)
#' dir.exists(paths$af_input)
#' dir.exists(paths$af_output)
#' @export
prepare_af3_home <- function(af_home = Sys.getenv("AF_HOME"),
        create_dirs = TRUE, set_env = TRUE, input_dir = "af_input",
        output_dir = "af_output") {
    if (!is.character(af_home) || length(af_home) != 1L || !nzchar(af_home)) {
        stop(
            "'af_home' must be a non-empty character scalar, or AF_HOME ",
            "must be set.",
            call. = FALSE
        )
    }

    af_home <- normalizePath(af_home, mustWork = FALSE)
    paths <- list(
        af_home = af_home,
        af_input = file.path(af_home, input_dir),
        af_output = file.path(af_home, output_dir),
        export_command = paste("export AF_HOME=", shQuote(af_home), sep = "")
    )

    if (create_dirs) {
        dir.create(paths$af_input, recursive = TRUE, showWarnings = FALSE)
        dir.create(paths$af_output, recursive = TRUE, showWarnings = FALSE)
    }
    if (set_env) {
        Sys.setenv(AF_HOME = af_home)
    }

    paths
}

#' Stage one JSON file as the HPC AlphaFold wrapper input
#'
#' @param json_path Path to an AlphaFold 3 JSON file.
#' @inheritParams prepare_af3_home
#' @param overwrite Whether to overwrite an existing `af_input/fold_input.json`.
#'
#' @return Invisibly returns the path to `af_input/fold_input.json`.
#'
#' @details
#' Some HPC wrappers run AlphaFold 3 with
#' `--json_path=/root/af_input/fold_input.json`. In that setup, only the file
#' named `fold_input.json` is run, even if other JSON files are present in
#' `af_input`. Use this helper to stage the specific JSON you want to run.
#'
#' @examples
#' home <- file.path(tempdir(), "alphafold")
#' job <- af3_job("example", "GGGTTAGGGTTAGGGTTAGGG")
#' json <- tempfile(fileext = ".json")
#' write_af3_json(job, json)
#' staged <- stage_af3_fold_input(json, home)
#' file.exists(staged)
#' @export
stage_af3_fold_input <- function(json_path, af_home = Sys.getenv("AF_HOME"),
        create_dirs = TRUE, set_env = TRUE, input_dir = "af_input",
        output_dir = "af_output", overwrite = FALSE) {
    if (!file.exists(json_path)) {
        stop("'json_path' does not exist: ", json_path, call. = FALSE)
    }

    paths <- prepare_af3_home(
        af_home = af_home,
        create_dirs = create_dirs,
        set_env = set_env,
        input_dir = input_dir,
        output_dir = output_dir
    )
    destination <- file.path(paths$af_input, "fold_input.json")
    if (file.exists(destination) && !overwrite) {
        stop(
            "Refusing to overwrite existing fold_input.json. ",
            "Use overwrite = TRUE if that is intended.",
            call. = FALSE
        )
    }

    ok <- file.copy(json_path, destination, overwrite = overwrite)
    if (!ok) {
        stop("Failed to stage JSON at: ", destination, call. = FALSE)
    }

    invisible(destination)
}
