#' biologicSeqTools2: helper functions for the BABS sequencing workflows
#'
#' The package holds the functions behind the Crick BABS bulk RNA-seq workflow
#' (house templates `PartA_Automatic_Setup.Rmd`, `PartB_Analysis.Rmd` and
#' `PartC_Database_Upload.Rmd`) and the single-cell viewer upload scripts.
#'
#' @section Workflow:
#' * **Part A, set-up:** [assembleBiologicProject()] writes the settings file;
#'   the template then creates a [bioLOGIC-class] object and calls
#'   [setMountingPoint()], [setAnalysisPaths()], [setCrickGenomeAndGeneNameTable()],
#'   [createAnalysisFolders()], [setDataBaseParameters()] and [addGeneAnnotation()].
#' * **Part B, analysis:** [createDdsObject()], [addCoVar()], [doPCA()],
#'   [doLinearFittings()], [LRTanalysis()], [DGEanalysis()],
#'   [datatable.to.website.ptm()], [createAndFormatExcelOutputFiles()],
#'   [create.gsea.rnk.files()] and [create.gmt.file.from.ref.data.table()].
#' * **Part C, database and website:** [upload.pca.table.to.db()],
#'   [upload.datatable.to.database()], [inferDBcategories()],
#'   [createSettingsJSON()], [add.category.to.lab.reference.table.hs()],
#'   [import.db.table.from.db()] and [add2labCatSelectionDBtable()].
#'
#' @section Performance options:
#' The independent DESeq2 fits in [DGEanalysis()] and [LRTanalysis()] (one per
#' comparison) run in parallel forked R processes when more than one core is
#' available: set `options(biologicSeqTools2.cores = n)`, or run inside a Slurm
#' job, where `SLURM_CPUS_PER_TASK` is used. Without either, and always on
#' Windows, the fits run one after the other. Results are identical either way.
#' The rlog / variance-stabilising transformation of `obj@ObjDds` is computed
#' once per object and reused by [addCoVar()], [doPCA()], [doLinearFittings()]
#' and [createSampleDendrogram()].
#'
#' @section Global variables used by some functions:
#' Several functions read variables that the house templates define in the
#' global environment, for example `db.pwd`, `host`, `db.user`, `sample.colors`,
#' `primDataDB`, `relevant.genes` and `Obio`. The documentation of each
#' function lists the variables it reads.
#'
#' @keywords internal
"_PACKAGE"
