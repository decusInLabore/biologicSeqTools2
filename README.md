# biologicSeqTools2

Helper functions behind the Crick BABS bulk RNA-seq workflow and the upload of
results to the **bioLOGIC** database and website, plus helpers used by the
single-cell viewer scripts.

A project lives in one S4 object of class `bioLOGIC` (by convention `Obio`)
that collects the design, counts, DESeq2 results, PCA, heatmap ordering and
database settings. The house workflow runs it in three R Markdown templates:

| Part | Template | Main functions |
|---|---|---|
| A, set-up | `PartA_Automatic_Setup.Rmd` | `assembleBiologicProject()`, `setMountingPoint()`, `setAnalysisPaths()`, `setCrickGenomeAndGeneNameTable()`, `createAnalysisFolders()`, `setDataBaseParameters()`, `addGeneAnnotation()` |
| B, analysis | `PartB_Analysis.Rmd` | `createDdsObject()`, `addCoVar()`, `doPCA()`, `doLinearFittings()`, `LRTanalysis()`, `DGEanalysis()`, `datatable.to.website.ptm()`, `createAndFormatExcelOutputFiles()`, `create.gsea.rnk.files()` |
| C, database and website | `PartC_Database_Upload.Rmd` | `upload.pca.table.to.db()`, `upload.datatable.to.database()`, `inferDBcategories()`, `createSettingsJSON()`, `add.category.to.lab.reference.table.hs()`, `import.db.table.from.db()`, `add2labCatSelectionDBtable()` |

It also contains generators for shell scripts (nf-core, alignment, Trim
Galore, RNA-SeQC, SRA download) and Excel/heatmap helpers.

## Installation

```r
install.packages("remotes")
remotes::install_github("decusInLabore/biologicSeqTools2", build_vignettes = TRUE)
## development branch (until it is merged):
## remotes::install_github("decusInLabore/biologicSeqTools2", ref = "optim_2026_12", build_vignettes = TRUE)
```

DESeq2 and biomaRt come from Bioconductor; set
`options(repos = BiocManager::repositories())` first if `remotes` cannot find
them.

## Getting started

```r
library(biologicSeqTools2)
vignette("biologicSeqTools2")   # step-by-step guide (needs build_vignettes = TRUE)
?biologicSeqTools2              # package overview: workflow, options, global variables
?DGEanalysis                    # every function documents arguments, return value and side effects
```

A minimal Part B run on a `bioLOGIC` object with `dfDesign`, `dfModel` and
`RSEMcountMatrix`:

```r
Obio <- createDdsObject(Obio)
Obio <- addCoVar(Obio, avgCountCutOffperSample = 1, selectionColName = "aboveCutOff",
                 dfBaseData = Obio@DESeqNormReadCountsTable,
                 rowNameID = Obio@parameterList$primaryAlignmentGeneID)
Obio <- doPCA(Obio, pcaDimensionsToInvestigate = 1:5, Ntop4pca = 500,
              avgCountCutOffperSample = 0, pcaSelectionVec = NULL)
Obio <- LRTanalysis(Obio, createNewResultTable = TRUE)
Obio <- DGEanalysis(Obio, createNewResultTable = TRUE)
```

Database passwords belong in a file only you can read (or an environment
variable), never in scripts:

```r
db.pwd <- readLines("~/secure/db_password.txt", n = 1)
```

## Performance

On the RN19010 project (16 samples, 78,348 genes) Part B runs three to four times
faster than before with identical results: the rlog/VST transformation is
computed once instead of five times, the per-comparison DESeq2 fits run in
parallel, and the heatmap preprocessing no longer loops over rows. Parallel
fits use `options(biologicSeqTools2.cores = n)` or, inside a Slurm job,
`SLURM_CPUS_PER_TASK`; otherwise (and on Windows) they run serially.

| RN19010 (16 samples, 78,348 genes), package time | original | new |
|---|---|---|
| Part B analysis | 1419 s | 346 s |
| `datatable.to.website.ptm()` | 576 s | 25 s |
| `DGEanalysis()` (4 comparisons) | 338 s | 124 s |
| `doPCA()` + 2 x `doLinearFittings()` | 188 s | 6 s |

Measured on the Crick HPC with 8 cores; outputs verified identical (see `dev/REVIEW_2026-12.md`).

## Development

* Code: `R/` (ten topic files), documentation generated with roxygen2.
* Tests: `tests/testthat` (reference outputs of the original code in
  `tests/testthat/fixtures`, regenerated with `dev/tests/make_reference.R`).
  MySQL tests run when `BST_TEST_MYSQL_*` variables are set.
* Code review, equivalence testing and the list of known issues:
  [`dev/REVIEW_2026-12.md`](dev/REVIEW_2026-12.md); changes: [`NEWS.md`](NEWS.md).

## License

MIT, see [LICENSE.md](LICENSE.md).
