## Outputs of the optimised code must equal those of the original code
## (stored in fixtures/reference_outputs.rds by dev/tests/make_reference.R).
## A small numeric tolerance keeps the test portable across DESeq2/R versions;
## bit-identity on the same software stack is checked by the equivalence harness
## described in dev/REVIEW_2026-12.md.

ref <- readRDS(test_path("fixtures", "reference_outputs.rds"))
new <- suppressWarnings(suppressMessages(run_reference_pipeline()))

for (nm in names(ref)) {
    local({
        nm <- nm
        test_that(paste("output unchanged:", nm), {
            expect_equal(new[[nm]], ref[[nm]], tolerance = 1e-10)
        })
    })
}
