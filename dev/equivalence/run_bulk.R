## Usage: Rscript run_bulk.R <label>   (env BST_LIB = library holding the biologicSeqTools2 under test)
args <- commandArgs(TRUE); LABEL <- args[1]; STAGES <- if (length(args) > 1) strsplit(args[2], "")[[1]] else c("A","B","C")
WS <- "<WORKSPACE>"
.libPaths(c(Sys.getenv("BST_LIB"), .libPaths()))
source(file.path(WS, "bst_work/harness/capture.R"))
RUN <- file.path(WS, "bst_work/run/proj"); OUT <- file.path(WS, "bst_work/runs", LABEL)
SW <- file.path(RUN, "scripts/bulkRNAseq_workflow")
unlink(RUN, recursive = TRUE); unlink(OUT, recursive = TRUE); dir.create(OUT, recursive = TRUE)
dir.create(dirname(RUN), showWarnings = FALSE)
stopifnot(file.copy(file.path(WS, "bst_work/seed/proj"), dirname(RUN), recursive = TRUE))
bst_drop_db("bstopt")
library(biologicSeqTools2)
cat("[run] package from:", find.package("biologicSeqTools2"), "\n")
bst_capture_init(file.path(OUT, "cap"))
set.seed(1)
tm <- list()
render1 <- function(rmd) {
    e <- new.env(parent = globalenv()); e$db.pwd <- bst_db_pwd()
    t0 <- proc.time()[["elapsed"]]
    owd <- setwd(SW); on.exit(setwd(owd))
    knitr::opts_knit$set(root.dir = SW)
    knitr::opts_chunk$set(fig.path = file.path(RUN, "knit_fig", paste0(sub(".Rmd", "", rmd), "-")))
    knitr::knit(file.path(SW, rmd), output = file.path(RUN, "knit_md", sub(".Rmd", ".md", rmd)), envir = e, quiet = TRUE)
    proc.time()[["elapsed"]] - t0
}
dir.create(file.path(RUN, "knit_md"), showWarnings = FALSE)
if ("A" %in% STAGES) tm$A <- render1("PartA_Automatic_Setup.Rmd")
if ("B" %in% STAGES) tm$B <- render1("PartB_Analysis.Rmd")
if ("C" %in% STAGES) { t0 <- proc.time()[["elapsed"]]; source(file.path(WS, "bst_work/harness/partC_driver.R"), local = globalenv()); tm$C <- proc.time()[["elapsed"]] - t0 }
if ("F" %in% STAGES) { t0 <- proc.time()[["elapsed"]]; source(file.path(WS, "bst_work/harness/fixtures_driver.R"), local = globalenv()); tm$F <- proc.time()[["elapsed"]] - t0 }
if ("S" %in% STAGES) { t0 <- proc.time()[["elapsed"]]; source(file.path(WS, "bst_work/harness/sc_driver.R"), local = globalenv()); tm$S <- proc.time()[["elapsed"]] - t0 }
setwd(WS)
write.table(data.frame(stage = names(tm), seconds = unlist(tm)), file.path(OUT, "stage_times.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
unlink(file.path(RUN, "knit_tmp"), recursive = TRUE)
bst_hash_files(RUN, file.path(OUT, "files.tsv"))
bst_hash_db("bstopt", file.path(OUT, "db.tsv"))
bst_drop_db("bstopt")
file.rename(RUN, file.path(OUT, "proj"))
print(unlist(tm)); cat("[run] done\n")
