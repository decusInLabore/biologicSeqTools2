.libPaths(c("<WORKSPACE>/bst_work/rlib_main", .libPaths())); suppressPackageStartupMessages(library(biologicSeqTools2))
source("<WORKSPACE>/bst_work/harness/capture.R")
A <- "<WORKSPACE>/bst_work/runs/old2/proj"; B <- "<WORKSPACE>/bst_work/runs/new3/proj"; fs <- readLines("<WORKSPACE>/bst_work/logs/differ_files.txt")
pdftxt <- function(f) { x <- readBin(f, "raw", file.size(f)); s <- rawToChar(x[x != as.raw(0)]); gsub("/(CreationDate|ModDate) \\([^)]*\\)", "", s, useBytes = TRUE) }
xlsx <- function(f) { sh <- openxlsx::getSheetNames(f); lapply(setNames(sh, sh), function(s) openxlsx::read.xlsx(f, sheet = s)) }
robj <- function(f) { e <- new.env(); load(f, envir = e); lapply(as.list(e), function(o) { if (methods::is(o, "bioLOGIC")) o@plotCollection <- list(); o }) }
png <- function(f) png::readPNG(f)
res <- sapply(fs, function(f) {
  fa <- file.path(A, f); fb <- file.path(B, f); ext <- tolower(tools::file_ext(f))
  tryCatch(switch(ext,
    pdf = if (identical(pdftxt(fa), pdftxt(fb))) "same (timestamps only)" else "DIFFERENT",
    xlsx = if (identical(xlsx(fa), xlsx(fb))) "same content" else "DIFFERENT",
    robj = if (identical(bst_hash(robj(fa)), bst_hash(robj(fb)))) "same objects (excl. plots)" else "DIFFERENT",
    png = { a <- png(fa); b <- png(fb); if (identical(dim(a), dim(b)) && max(abs(a - b)) == 0) "same pixels" else paste("pixels differ:", round(mean(a != b), 4)) },
    md = { a <- readLines(fa); b <- readLines(fb); d <- which(a != b); paste("lines differ:", length(d), "/", length(a), if (length(d)) paste0("e.g. [", substr(a[d[1]], 1, 80), "] vs [", substr(b[d[1]], 1, 80), "]") else "") },
    "unknown"), error = function(e) paste("error:", conditionMessage(e)))
})
out <- data.frame(file = fs, result = unname(res)); write.table(out, "<WORKSPACE>/bst_work/logs/file_content_compare.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
print(table(sub(":.*", "", out$result))); print(out[!grepl("^same", out$result), ], row.names = FALSE)
