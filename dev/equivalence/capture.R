## -----------------------------------------------------------------------------
## Equivalence harness for biologicSeqTools2
## Wraps every exported function so that each *top-level* call records its
## arguments, return value, error and run time. Nested calls (package functions
## calling each other) run unwrapped. The wrapper is a pure pass-through:
## orig(...) receives exactly the caller's arguments.
## -----------------------------------------------------------------------------
.bstcap <- new.env()

bst_norm <- function(x, depth = 0L) {
    if (depth > 60L) return("<deep>")
    if (inherits(x, "ggplot")) {
        ld <- tryCatch(
            lapply(seq_along(x$layers), function(i) ggplot2::layer_data(x, i)),
            error = function(e) paste("layer_data error:", conditionMessage(e))
        )
        return(list("<ggplot>", bst_norm(ld, depth + 1L), bst_norm(unclass(x$labels), depth + 1L)))
    }
    if (inherits(x, "gtable") || inherits(x, "grob")) return(list("<grob>", class(x)))
    if (is.environment(x)) return("<env>")
    if (is.function(x)) return(c("<fun>", deparse(x)))
    if (inherits(x, "formula")) return(c("<formula>", deparse(x)))
    if (is.language(x)) return(c("<lang>", deparse(x)))
    if (isS4(x)) {
        sl <- methods::slotNames(x)
        out <- lapply(sl, function(s) bst_norm(methods::slot(x, s), depth + 1L))
        names(out) <- sl
        return(c(list("<S4>", class(x)), out))
    }
    at <- attributes(x)
    if (is.list(x)) {
        y <- lapply(unclass(x), bst_norm, depth = depth + 1L)
    } else {
        y <- x
        attributes(y) <- NULL
    }
    if (!is.null(at)) {
        at <- lapply(at, function(a) if (is.atomic(a) && !isS4(a)) a else bst_norm(a, depth + 1L))
        attributes(y) <- at
    }
    y
}

bst_hash <- function(x) {
    nx <- tryCatch(bst_norm(x), error = function(e) paste("norm error:", conditionMessage(e)))
    if (requireNamespace("digest", quietly = TRUE)) {
        digest::digest(nx, algo = "xxhash64")
    } else {
        f <- tempfile(); on.exit(unlink(f))
        saveRDS(nx, f, compress = FALSE)
        unname(tools::md5sum(f))
    }
}

bst_capture_init <- function(capdir, exclude = c("excel"), save_objects = TRUE) {
    dir.create(capdir, recursive = TRUE, showWarnings = FALSE)
    .bstcap$dir <- capdir
    .bstcap$n <- 0L
    .bstcap$depth <- 0L
    .bstcap$save <- save_objects
    .bstcap$log <- file.path(capdir, "calls.tsv")
    cat("id\tname\ttime_s\targs_hash\tvalue_hash\tvisible\terror\n", file = .bstcap$log)
    ns <- asNamespace("biologicSeqTools2")
    envs <- list(ns)
    if ("package:biologicSeqTools2" %in% search()) envs <- c(envs, as.environment("package:biologicSeqTools2"))
    n <- 0L
    for (nm in setdiff(getNamespaceExports("biologicSeqTools2"), exclude)) {
        f <- get(nm, envir = ns)
        if (!is.function(f)) next
        w <- bst_make_wrapper(f, nm)
        for (env in envs) {
            if (exists(nm, envir = env, inherits = FALSE)) {
                unlockBinding(nm, env); assign(nm, w, envir = env); lockBinding(nm, env)
            }
        }
        n <- n + 1L
    }
    message("[capture] wrapped ", n, " exported functions; log: ", .bstcap$log)
    invisible(n)
}

bst_make_wrapper <- function(orig, name) {
    force(orig); force(name)
    function(...) {
        .bstcap$depth <- .bstcap$depth + 1L
        on.exit(.bstcap$depth <- .bstcap$depth - 1L, add = TRUE)
        if (.bstcap$depth > 1L) return(orig(...))
        .bstcap$n <- .bstcap$n + 1L
        id <- .bstcap$n
        args <- tryCatch(list(...), error = function(e) list(error = conditionMessage(e)))
        set.seed(10000L + id)
        t0 <- proc.time()[["elapsed"]]
        res <- tryCatch(
            list(v = withVisible(orig(...)), err = NA_character_),
            error = function(e) list(v = list(value = NULL, visible = FALSE), err = conditionMessage(e))
        )
        el <- proc.time()[["elapsed"]] - t0
        vh <- if (is.na(res$err)) bst_hash(res$v$value) else NA_character_
        ah <- bst_hash(args)
        cat(id, name, sprintf("%.3f", el), ah, vh, res$v$visible,
            gsub("[\t\n\r]", " ", res$err), sep = "\t", file = .bstcap$log, append = TRUE)
        cat("\n", file = .bstcap$log, append = TRUE)
        if (isTRUE(.bstcap$save)) {
            saveRDS(list(id = id, name = name, args = args, value = res$v$value, error = res$err, time = el),
                    file.path(.bstcap$dir, sprintf("%04d_%s.rds", id, name)), compress = FALSE)
        }
        if (!is.na(res$err)) stop(res$err, call. = FALSE)
        if (isTRUE(res$v$visible)) res$v$value else invisible(res$v$value)
    }
}

## Hash every file below `root` (relative paths), for run-level comparison.
bst_hash_files <- function(root, out) {
    fs <- list.files(root, recursive = TRUE, all.files = TRUE, no.. = TRUE)
    fs <- fs[!dir.exists(file.path(root, fs))]
    md5 <- unname(tools::md5sum(file.path(root, fs)))
    sz <- file.size(file.path(root, fs))
    df <- data.frame(file = fs, size = sz, md5 = md5, stringsAsFactors = FALSE)
    write.table(df[order(df$file), ], out, sep = "\t", row.names = FALSE, quote = FALSE)
    invisible(df)
}

## Read a password from the house file without printing it.
bst_db_pwd <- function(fn = "/nemo/stp/babs/working/boeings/Projects/reference_data/pwd_folder/babs.txt") {
    as.vector(read.delim(fn, header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
}

## Hash all test_data tables with a given prefix (content ordered, plus DDL).
bst_hash_db <- function(prefix, out, host = "clvd1-db-u-p-31.thecrick.org", port = 6008,
                        db = "test_data", user = "babs") {
    con <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = bst_db_pwd(), host = host, port = port, dbname = db)
    on.exit(DBI::dbDisconnect(con))
    tbs <- DBI::dbGetQuery(con, paste0("SHOW TABLES LIKE '", prefix, "%'"))[[1]]
    rows <- lapply(tbs, function(tb) {
        d <- DBI::dbReadTable(con, tb)
        if (ncol(d) > 0) d <- d[do.call(order, unname(as.list(d))), , drop = FALSE]
        rownames(d) <- NULL
        ddl <- DBI::dbGetQuery(con, paste0("SHOW CREATE TABLE `", tb, "`"))[1, 2]
        ddl <- gsub(" AUTO_INCREMENT=[0-9]+", "", ddl)
        data.frame(table = tb, nrow = nrow(d), ncol = ncol(d), content = bst_hash(d), ddl = bst_hash(ddl))
    })
    df <- if (length(rows)) do.call(rbind, rows) else data.frame(table = character(), nrow = integer(), ncol = integer(), content = character(), ddl = character())
    write.table(df, out, sep = "\t", row.names = FALSE, quote = FALSE)
    invisible(df)
}

bst_drop_db <- function(prefix, host = "clvd1-db-u-p-31.thecrick.org", port = 6008, db = "test_data", user = "babs") {
    stopifnot(nchar(prefix) >= 5)
    con <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = bst_db_pwd(), host = host, port = port, dbname = db)
    on.exit(DBI::dbDisconnect(con))
    tbs <- DBI::dbGetQuery(con, paste0("SHOW TABLES LIKE '", prefix, "%'"))[[1]]
    for (tb in tbs) DBI::dbExecute(con, paste0("DROP TABLE `", tb, "`"))
    invisible(tbs)
}
