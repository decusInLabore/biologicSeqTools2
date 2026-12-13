## Defining the class bioLOGIC                                               ##


#' The bioLOGIC data storage class
#'
#' @description
#' S4 class that holds all data, parameters and results of a Crick BABS
#' RNA-seq project (by convention the object is called `Obio`). It is created
#' in Part A setup, filled by the Part B analysis functions (DESeq2, PCA,
#' enrichment) and read by the Part C database upload and report scripts.
#'
#' @slot clusterSigEnrichmentList list. Cluster signature enrichment results.
#' @slot documentationParams list. Parameters for the documentation/report.
#' @slot sampleDetailList list. Sample details.
#' @slot dbDetailList list. Database login and table details.
#' @slot projectDetailList list. Project details.
#' @slot scDetailList list. Single-cell sample details.
#' @slot referenceTableList list. Reference tables.
#' @slot parameterList list. Analysis parameters, e.g. `batchMode`,
#'   `parallelProcessing`, `primaryAlignmentGeneID`, `geneIDcolumn`,
#'   `reportTableDir`, `DESeq2ToBeNormalized`, `DEseq2betaPrior`.
#' @slot dfGeneAnnotation data.frame. Gene annotation (one row per gene).
#' @slot dfPCA data.frame. PCA sample coordinates (see [doPCA()]).
#' @slot dfPCAgenes data.frame. Per-gene PCA loading statistics.
#' @slot PCApercentVar numeric. Fraction of variance per principal component.
#' @slot dfTPM data.frame. TPM table.
#' @slot dfFPKM data.frame. FPKM table.
#' @slot RSEMcountMatrix matrix. Raw count matrix, genes in rows, samples
#'   (named by `sample.id`) in columns.
#' @slot dfDesign data.frame. Sample design; minimally `sample.id`,
#'   `sample.group` and `dataseries`. Recommended `sample.id` format:
#'   dataseries_sampleGroup_replicate, e.g. WT_Treated0h_Rep1. May contain
#'   `replicate`, `comp_` and `LRT_` columns.
#' @slot dfModel data.frame. DESeq2 model definitions, one row per test
#'   (columns such as `test`, `model`, `reducedModel`, `comparisonID`,
#'   `comparison`, `normalizeAllSamplesTogether`, `betaPrior`); used by
#'   [DGEanalysis()] and [LRTanalysis()].
#' @slot dfSummary data.frame. Summary table.
#' @slot databaseTable data.frame. Table prepared for database upload.
#' @slot reportVec character. Text for the report.
#' @slot scriptVec character. Details on scripts used.
#' @slot documentationVector character. Text for the documentation.
#' @slot GSEAtableList list. GSEA result tables.
#' @slot categoryViewTableList list. categoryView tables.
#' @slot plotCollection list. Plots (mostly ggplot objects).
#' @slot ObjDds DESeqDataSet. Fitted project-wide DESeq2 object (see
#'   [createDdsObject()]).
#' @slot DESeqNormReadCountsTable data.frame. DESeq2-normalised read counts.
#' @slot DEseq2contrastTable data.frame. DESeq2 Wald contrast results.
#' @slot DEseq2LRTtable data.frame. DESeq2 likelihood ratio test results.
#' @slot enrichmentList list. Enrichment results.
#' @slot dataTableList list. Further result tables (e.g. `dfRowVar`).
#' @section Side effects:
#'   None. Defining the class registers it in the package namespace.
#' @examples
#' \dontrun{
#' Obio <- new("bioLOGIC", parameterList = list(batchMode = FALSE))
#' slotNames(Obio)
#' }
#' @seealso [add2vec()], [createDdsObject()], [DGEanalysis()]
#' @family bioLOGIC object functions
#' @export
#' @import DESeq2
#' @import methods
setClass(
    "bioLOGIC",
    representation(
        clusterSigEnrichmentList = "list",
        documentationParams = "list",
        sampleDetailList = "list",
        dbDetailList = "list",
        projectDetailList = "list",
        scDetailList = "list",
        referenceTableList = "list",
        parameterList = "list",
        dfGeneAnnotation = "data.frame",
        dfPCA = "data.frame",
        dfPCAgenes = "data.frame",
        PCApercentVar = "numeric",
        dfTPM = "data.frame",
        dfFPKM = "data.frame",
        RSEMcountMatrix = "matrix",
        dfDesign = "data.frame",
        dfModel = "data.frame",
        dfSummary = "data.frame",
        databaseTable = "data.frame",
        reportVec = "character",
        scriptVec = "character",
        documentationVector = "character",
        GSEAtableList = "list",
        categoryViewTableList = "list",
        plotCollection = "list",
        ObjDds = "DESeqDataSet",
        DESeqNormReadCountsTable = "data.frame",
        DEseq2contrastTable = "data.frame",
        DEseq2LRTtable = "data.frame",
        enrichmentList = "list",
        dataTableList = "list"
    )
)

## Done Defining class bioLOGIC                                              ##
###############################################################################


###############################################################################
## Add to script vector                                                      ##
#' Append values to a vector slot of a bioLOGIC object
#'
#' @description
#' Appends one or more elements to a vector slot such as `reportVec`,
#' `scriptVec` or `documentationVector`. Used throughout the workflow to
#' collect report and documentation text.
#'
#' @param obj A `bioLOGIC` object.
#' @param slot_name Character, name of the slot to extend (e.g.
#'   `"reportVec"`, `"scriptVec"` or `"documentationVector"`).
#' @param value Element(s) to append; combined with the current slot content
#'   by `c()`.
#' @return The `bioLOGIC` object with `slot(obj, slot_name)` replaced by
#'   `c(slot(obj, slot_name), value)`.
#' @details
#' * Implemented as `slot<-`(obj, slot_name, value = c(old, value)); the
#'   class of the result must be valid for the slot, otherwise an error is
#'   raised.
#' @section Side effects:
#'   None.
#' @examples
#' \dontrun{
#' Obio <- add2vec(
#'     obj = Obio,
#'     slot_name = "documentationVector",
#'     value = "DESeq2 analysis performed."
#' )
#' }
#' @seealso [createDdsObject()]
#' @family bioLOGIC object functions
#' @export
setGeneric(
    name = "add2vec",
    def = function(obj, slot_name, value) {
        `slot<-`(obj, slot_name, value = c(slot(obj, slot_name), value))
    }
)
