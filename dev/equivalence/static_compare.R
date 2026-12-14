## Compare all namespace objects of biologicSeqTools2 between two libraries.
args <- commandArgs(TRUE); libA <- args[1]; libB <- args[2]; out <- args[3]
snap <- function(lib) {
  cmd <- sprintf('suppressMessages(suppressWarnings(loadNamespace("biologicSeqTools2", lib.loc="%s"))); ns <- asNamespace("biologicSeqTools2");
  canon <- function(e) { if (is.call(e)) { l <- as.list(e); if (identical(l[[1]], as.name("="))) l[[1]] <- as.name("<-"); for (i in seq_along(l)) if (is.call(l[[i]])) l[[i]] <- canon(l[[i]]); e <- as.call(l); if (identical(l[[1]], as.name("{")) && length(l) == 2L) e <- l[[2]] }; e };
  cdep <- function(fn) { if (!is.function(fn)) return(deparse(fn)); b <- canon(body(fn)); fo <- formals(fn); c(deparse(fo), deparse(b)) };
  f <- function(x, nm) { if (methods::is(x, "standardGeneric")) { m <- tryCatch(methods::getMethod(nm, "ANY", where = ns), error = function(e) NULL);
     list(type="generic", formals=deparse(formals(x)), def=if (is.null(m)) "none" else cdep(m@.Data)) }
     else if (is.function(x)) list(type="function", def=cdep(x)) else list(type=class(x)[1], def=tryCatch(deparse(x), error=function(e) "?")) };
  nms <- ls(ns, all.names = TRUE); nms <- nms[!grepl("^\\\\.__", nms)]
  res <- setNames(lapply(nms, function(n) f(get(n, envir = ns), n)), nms)
  res[[".class_bioLOGIC"]] <- list(type="class", def=deparse(methods::getClass("bioLOGIC", where = ns)@slots))
  res[[".exports"]] <- list(type="exports", def=sort(getNamespaceExports(ns)))
  saveRDS(res, "%s")', lib, tf <- tempfile(fileext=".rds"))
  system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(cmd)))
  readRDS(tf)
}
A <- snap(libA); B <- snap(libB)
all <- union(names(A), names(B))
st <- sapply(all, function(n) if (is.null(A[[n]])) "only_new" else if (is.null(B[[n]])) "only_old" else if (identical(A[[n]], B[[n]])) "identical" else "changed")
df <- data.frame(object = all, status = st); df <- df[order(df$status != "changed", df$object), ]
write.table(df, out, sep = "\t", row.names = FALSE, quote = FALSE)
print(table(df$status)); print(df[df$status != "identical", ], row.names = FALSE)
