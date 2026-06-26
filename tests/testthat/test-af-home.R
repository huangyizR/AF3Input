test_that("prepare_af3_home creates expected directories", {
    old_home <- Sys.getenv("AF_HOME", unset = NA_character_)
    on.exit({
        if (is.na(old_home)) {
            Sys.unsetenv("AF_HOME")
        } else {
            Sys.setenv(AF_HOME = old_home)
        }
    })

    home <- file.path(tempdir(), "af3-home-test")
    paths <- prepare_af3_home(home)

    expect_true(dir.exists(paths$af_input))
    expect_true(dir.exists(paths$af_output))
    expect_equal(Sys.getenv("AF_HOME"), normalizePath(home, mustWork = FALSE))
    expect_match(paths$export_command, "export AF_HOME=")
})

test_that("stage_af3_fold_input copies one JSON for wrapper use", {
    home <- file.path(tempdir(), "af3-stage-test")
    job <- af3_job("example", "GGGTTAGGGTTAGGGTTAGGG")
    json <- tempfile(fileext = ".json")
    write_af3_json(job, json)

    staged <- stage_af3_fold_input(json, home)
    expect_true(file.exists(staged))
    expect_equal(basename(staged), "fold_input.json")
    expect_error(stage_af3_fold_input(json, home), "Refusing to overwrite")

    staged_again <- stage_af3_fold_input(json, home, overwrite = TRUE)
    expect_equal(staged_again, staged)
})
