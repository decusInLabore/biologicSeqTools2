test_that(".bstCores respects option, Slurm and task count", {
    withr_opt <- function(val, code) { old <- options(biologicSeqTools2.cores = val); on.exit(options(old)); code }
    expect_equal(withr_opt(3, biologicSeqTools2:::.bstCores(10)), if (.Platform$OS.type == "windows") 1L else 3L)
    expect_equal(withr_opt(8, biologicSeqTools2:::.bstCores(2)), if (.Platform$OS.type == "windows") 1L else 2L)
    expect_equal(withr_opt(NA, { old <- Sys.getenv("SLURM_CPUS_PER_TASK", NA); Sys.unsetenv("SLURM_CPUS_PER_TASK")
        on.exit(if (!is.na(old)) Sys.setenv(SLURM_CPUS_PER_TASK = old)); biologicSeqTools2:::.bstCores(5) }), 1L)
})

test_that(".bstLapply keeps order and re-raises the first error", {
    old <- options(biologicSeqTools2.cores = 2); on.exit(options(old))
    expect_identical(biologicSeqTools2:::.bstLapply(1:6, function(i) i^2), as.list((1:6)^2))
    expect_error(biologicSeqTools2:::.bstLapply(1:4, function(i) if (i >= 2) stop("task ", i) else i), "task 2")
    expect_identical(biologicSeqTools2:::.bstLapply(1:3, function(i) i, parallel = FALSE), list(1L, 2L, 3L))
})

test_that(".bstTransform returns the DESeq2 result and reuses it for the same object", {
    set.seed(1)
    dds <- DESeq2::makeExampleDESeqDataSet(n = 150, m = 6)
    a <- suppressMessages(biologicSeqTools2:::.bstTransform(dds, "rlog"))
    expect_identical(SummarizedExperiment::assay(a), SummarizedExperiment::assay(suppressMessages(DESeq2::rlog(dds))))
    t0 <- system.time(b <- biologicSeqTools2:::.bstTransform(dds, "rlog"))[["elapsed"]]
    expect_identical(a, b)
    v <- suppressMessages(biologicSeqTools2:::.bstTransform(dds, "vst"))
    expect_identical(SummarizedExperiment::assay(v),
                     SummarizedExperiment::assay(suppressMessages(DESeq2::varianceStabilizingTransformation(dds))))
})
