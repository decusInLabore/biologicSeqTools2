## Regenerate tests/testthat/fixtures/reference_outputs.rds with the ORIGINAL code
## (main branch a5d1dc9), e.g. on the HPC:
##   Rscript -e '.libPaths(c("<lib with main installed>", .libPaths())); source("dev/tests/make_reference.R")'
## Run from the package root.
suppressPackageStartupMessages(library(biologicSeqTools2))
stopifnot(file.exists("tests/testthat/helper-data.R"))
source("tests/testthat/helper-data.R")
ref <- run_reference_pipeline()
attr(ref, "generated_with") <- list(
    package_path = find.package("biologicSeqTools2"),
    version = as.character(utils::packageVersion("biologicSeqTools2")),
    DESeq2 = as.character(utils::packageVersion("DESeq2")),
    R = R.version.string, date = format(Sys.time())
)
saveRDS(ref, "tests/testthat/fixtures/reference_outputs.rds", version = 2)
message("reference written: ", paste(names(ref), collapse = ", "))
