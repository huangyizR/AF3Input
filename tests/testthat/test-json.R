test_that("AF3 job has expected AlphaFold 3 fields", {
    job <- af3_job(
        name = "example",
        dna_sequence = "GGGTTAGGGTTAGGGTTAGGG",
        ions = list(list(code = "K", copies = 2)),
        seeds = c(1, 2)
    )
    expect_equal(job$dialect, "alphafold3")
    expect_equal(job$version, 4L)
    expect_length(job$sequences, 2L)
    expect_equal(job$sequences[[2L]]$ligand$ccdCodes[[1L]], "K")
})

test_that("AF3 job can emit version 3 without descriptions", {
    job <- af3_job(
        name = "example",
        dna_sequence = "GGGTTAGGGTTAGGGTTAGGG",
        ions = list(list(code = "K", copies = 2)),
        add_complement = TRUE,
        description = "metadata",
        version = 3L
    )

    expect_equal(job$version, 3L)
    expect_null(job$sequences[[1L]]$dna$description)
    expect_null(job$sequences[[2L]]$dna$description)
    expect_null(job$sequences[[3L]]$ligand$description)
    expect_error(
        af3_job("bad", "GGGTTAGGG", version = 3L,
                include_descriptions = TRUE),
        "Description fields require"
    )
})

test_that("table writer allows configurable sequence and description columns", {
    x <- data.frame(
        candidate = "g4_1",
        score = -1.5,
        seq = "CCCTAACCCTAACCCTAACCCTAACCC",
        stringsAsFactors = FALSE
    )
    out_dir <- file.path(tempdir(), "af3input-test")
    paths <- write_af3_jsons_from_table(
        x,
        out_dir = out_dir,
        sequence_col = "seq",
        description_cols = c("candidate", "score"),
        name_cols = "candidate",
        score_col = "score",
        reverse_complement_negative = TRUE,
        ions = list(list(code = "K", copies = 1))
    )
    expect_length(paths, 1L)
    parsed <- jsonlite::read_json(paths[[1L]])
    expect_equal(parsed$sequences[[1L]]$dna$sequence,
                 "GGGTTAGGGTTAGGGTTAGGGTTAGGG")
    expect_match(parsed$sequences[[1L]]$dna$description,
                 "candidate=g4_1")
})

test_that("table writer can emit version 3 without descriptions", {
    x <- data.frame(
        candidate = "g4_1",
        score = -1.5,
        seq = "CCCTAACCCTAACCCTAACCCTAACCC",
        stringsAsFactors = FALSE
    )
    out_dir <- file.path(tempdir(), "af3input-test-v3")
    paths <- write_af3_jsons_from_table(
        x,
        out_dir = out_dir,
        sequence_col = "seq",
        description_cols = c("candidate", "score"),
        name_cols = "candidate",
        score_col = "score",
        reverse_complement_negative = TRUE,
        ions = list(list(code = "K", copies = 1)),
        version = 3L
    )

    parsed <- jsonlite::read_json(paths[[1L]])
    expect_equal(parsed$version, 3L)
    expect_null(parsed$sequences[[1L]]$dna$description)
    expect_null(parsed$sequences[[2L]]$ligand$description)
})
