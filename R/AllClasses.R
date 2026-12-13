## Defining the class bioLOGIC                                               ##


#' @title bioLOGIC
#'
#' @description This function defines the bioLOGIC data storage object
#' @param clusterSigEnrichmentList A list to store cluster signature enrichments
#' @param documentationParams A list to store documentation parameters
#' @param sampleDetailList A list to store sample details
#' @param dbDetailList A list to store database login details
#' @param projectDetailList A list to store project details
#' @param scDetailList A list to store single-cell sample details
#' @param referenceTableList A list to store reference tables
#' @param dfGeneAnnotation A data.frame to store gene annotation information
#' @param dfPCA A data.frame to store PCA results
#' @param dfPCAgenes A data.frame to store PCA genes
#' @param PCApercentVar A numeric vector to store PCA variation per dimension
#' @param dfTPM A data.frame to store the TPM table
#' @param dfFPKM A data.frame to store the TPM table
#' @param RSEMcountMatrix A RSEM count matrix. Matrix.
#' @param dfDesign A design data.frame. Should mimimally contain the columns sample.id, sample.group and dataseries. The ideal sample.id format is dataseries_sampleGroup_replicate. Example: WT_Treated0h_Rep1
#' @param dfSummary A slot for the summary data.frame
#' @param databaseTable Slot for a database table data.frame
#' @param reportVec A character vector containing information for the report
#' @param scriptVec A character vector containing details on used scripts
#' @param GSEAtableList A list to store GSEA result tables
#' @param documentationVector A character vector containing details for the documentation
#' @param categoryViewTableList A list storing categoryView tables
#' @param plotCollection A list to store plots
#' @param ObjDds A slot to store a DESeq2 dds object
#' @param DESeqNormReadCountsTable A data.frame for Normalised DEseq2 readcounts
#' @param DEseq2contrastTable A data.frame to store the DESeq2 contrast result table
#' @param DEseq2LRTtable A data.frame to store the DESeq2 LRT result table.
#' @param enrichmentList A list for enrichment results
#' @param dataTableList A list to store result tables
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
#' @title A method
#'
#' @description Method description
#' @param obj A bioLOGIC data object
#' @param slot_name character vector slot (e.g. reportVec, scriptVec or documentationVector) to which an element is to be added
#' @param value Element or string to be added to the above vector in the bioLOGIC object
#' @export


setGeneric(
    name = "add2vec",
    def = function(obj, slot_name, value) {
        `slot<-`(obj, slot_name, value = c(slot(obj, slot_name), value))
    }
)
