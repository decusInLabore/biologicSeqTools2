###############################################################################
## Internal helpers (not exported)                                           ##
## These helpers only change how fast results are produced, never what is    ##
## produced: cached transformations are returned only for an identical       ##
## DESeqDataSet, and parallel loops return their results in input order.     ##
###############################################################################

## Session cache for expensive, deterministic computations.
.bstCache <- new.env(parent = emptyenv())

#' Cached rlog / variance-stabilising transformation (internal)
#'
#' `DESeq2::rlog()` and `DESeq2::varianceStabilizingTransformation()` are
#' deterministic for a given `DESeqDataSet`. Several methods (`addCoVar()`,
#' `doPCA()`, `doLinearFittings()`, `createSampleDendrogram()`) transform the
#' same `obj@ObjDds` with default arguments; this helper computes the
#' transformation once per object and returns the stored result when it is
#' asked again for an `identical()` object. A different object replaces the
#' cache entry. Errors are not cached.
#'
#' @param dds A `DESeqDataSet`.
#' @param type `"rlog"` or `"vst"`.
#' @return The same object as `DESeq2::rlog(dds)` or
#'   `DESeq2::varianceStabilizingTransformation(dds)`.
#' @keywords internal
#' @noRd
.bstTransform <- function(dds, type = c("rlog", "vst")) {
    type <- match.arg(type)
    key <- paste0("transform_", type)
    ## The environment of the design formula is ignored in the comparison: a
    ## blind rlog/VST replaces the design by ~1, so it cannot affect the result.
    ## (A reloaded object still differs, e.g. in its dispersion-function closure,
    ## and is transformed again; reuse applies within one R session.)
    cmp <- .bstDdsKey(dds)
    hit <- .bstCache[[key]]
    if (!is.null(hit) && identical(hit$cmp, cmp)) {
        return(hit$value)
    }
    value <- if (type == "rlog") {
        DESeq2::rlog(dds)
    } else {
        DESeq2::varianceStabilizingTransformation(dds)
    }
    assign(key, list(cmp = cmp, value = value), envir = .bstCache)
    value
}

#' Comparison key of a DESeqDataSet for .bstTransform (internal)
#'
#' The object itself with the environment of its design formula set to the
#' empty environment (shallow copy; the count matrix is not duplicated).
#'
#' @param dds A `DESeqDataSet`.
#' @return A `DESeqDataSet`.
#' @keywords internal
#' @noRd
.bstDdsKey <- function(dds) {
    d <- tryCatch(dds@design, error = function(e) NULL)
    if (inherits(d, "formula")) {
        environment(d) <- emptyenv()
        dds@design <- d
    }
    dds
}

#' Number of worker processes for independent model fits (internal)
#'
#' Uses `getOption("biologicSeqTools2.cores")` if set, otherwise the Slurm
#' allocation (`SLURM_CPUS_PER_TASK`), otherwise 1 (serial, as before).
#' Always 1 on Windows. Never more than the number of tasks.
#'
#' @param n Number of independent tasks.
#' @return Integer(1) >= 1.
#' @keywords internal
#' @noRd
.bstCores <- function(n) {
    cores <- getOption("biologicSeqTools2.cores", NA)
    if (is.na(cores)) {
        slurm <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
        cores <- if (!is.na(slurm)) slurm else 1L
    }
    if (.Platform$OS.type == "windows") cores <- 1L
    max(1L, min(as.integer(cores), as.integer(n)))
}

#' Order-preserving lapply over independent tasks, optionally forked (internal)
#'
#' With one core this is `lapply()`. With more cores tasks run in forked
#' workers (`parallel::mclapply`); results come back in input order, a failed
#' worker re-raises the error of the first failing task (as the serial loop
#' would), and a worker that died without a result is recomputed serially.
#'
#' @param X Vector of task indices.
#' @param FUN Function of one task index.
#' @param parallel Logical; `FALSE` forces serial execution.
#' @return List of results, one per element of `X`.
#' @keywords internal
#' @noRd
.bstLapply <- function(X, FUN, parallel = TRUE) {
    cores <- if (isTRUE(parallel)) .bstCores(length(X)) else 1L
    if (cores <= 1L) {
        return(lapply(X, FUN))
    }
    res <- parallel::mclapply(X, FUN, mc.cores = cores, mc.preschedule = FALSE)
    for (k in seq_along(res)) {
        if (inherits(res[[k]], "try-error")) {
            stop(attr(res[[k]], "condition"))
        }
        if (is.null(res[[k]])) {
            res[k] <- list(FUN(X[[k]]))
        }
    }
    res
}
