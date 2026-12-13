## End of function                                                           ##
###############################################################################

#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @import openxlsx
#' @export
#'
createAndFormatExcelOutputFiles <- function(
  obj,
  metaCoreCountFilter = 1,
  customOutputCols = NULL,
  addedOutputCols = NULL
) {
    ###############################################################################
    ## Create Excel output table                                                 ##
    if (length(customOutputCols) > 0) {
        outCols <- customOutputCols
    } else {
        outCols <- c(
            obj@parameterList$geneIDcolumn,
            obj@parameterList$primaryAlignmentGeneID,
            "gene_description",
            "gene_type",
            names(obj@databaseTable)[grep("contrast_", names(obj@databaseTable))],
            names(obj@databaseTable)[grep("norm_counts_", names(obj@databaseTable))],
            names(obj@databaseTable)[grep("raw_counts_", names(obj@databaseTable))],
            "count_cut_off",
            "CoVar"
        )
    }

    if (length(addedOutputCols) > 0) {
        outCols <- c(
            outCols,
            addedOutputCols
        )
    }

    outCols <- outCols[outCols %in% names(obj@databaseTable)]

    dfOutput <- unique(obj@databaseTable[, outCols])

    ## Rename columns ##
    names(dfOutput) <- gsub("norm_counts_", "", names(dfOutput))
    comparisons <- names(obj@dfDesign)[grep("comp_", names(obj@dfDesign))]

    for (i in 1:length(comparisons)) {
        names(dfOutput) <- gsub(
            paste0("contrast_", i, "_"),
            "",
            names(dfOutput)
        )
    }


    outPutFN <- paste0(obj@parameterList$outputDir, obj@parameterList$project_id, ".result.table.txt")

    write.table(
        dfOutput,
        outPutFN,
        row.names = FALSE,
        sep = "\t"
    )

    ## Create Excel file ##
    # library(openxlsx)

    wb <- openxlsx::createWorkbook()
    sheet <- substr(paste0(obj@parameterList$project_id, "_full_DGE_result_list"), 1, 30)
    addWorksheet(wb, sheet)
    freezePane(wb, sheet, firstActiveRow = 2)

    ## Filter is inactivated, as it does not appear to be compatible with the current version of Excel
    # addFilter(wb, 1, row = 1, cols = 1:ncol(dfOutput))

    ## Style headers ##
    hs1 <- openxlsx::createStyle(
        fontColour = "#ffffff",
        fgFill = "#000000",
        halign = "CENTER",
        textDecoration = "Bold"
    )

    openxlsx::writeData(wb, 1, dfOutput, startRow = 1, startCol = 1, headerStyle = hs1)

    openxlsx::saveWorkbook(
        wb,
        gsub(".txt", ".xlsx", outPutFN),
        overwrite = TRUE
    )

    ## Done creating Excel output table                                          ##
    ###############################################################################

    ###############################################################################
    ## Create metacore table                                                     ##

    ## Apply minimal filtering ##
    df.metacore <- obj@databaseTable[obj@databaseTable$count_cut_off >= metaCoreCountFilter, ]

    ## select padj and logFC columns only ##
    sel.vec <- names(df.metacore)[grep("contrast_", names(df.metacore))]
    sel.vec <- sel.vec[-grep("stat", sel.vec)]
    sel.vec <- sel.vec[-grep("lg10p", sel.vec)]
    ## Remove contrast_x_ prefix > remove front 11 characters
    sel.vec <- append(obj@parameterList$geneIDcolumn, sel.vec)
    df.metacore <- unique(df.metacore[, sel.vec])

    ## Remove contrast_x_ tag from column labels ##
    comparisons <- names(obj@dfDesign)[grep("comp_", names(obj@dfDesign))]
    for (i in 1:length(comparisons)) {
        names(df.metacore) <- gsub(
            paste0("contrast_", i, "_"),
            "",
            names(df.metacore)
        )
    }

    outPutFN <- paste0(obj@parameterList$outputDir, obj@parameterList$project_id, ".metacore.input.file.txt")

    write.table(
        df.metacore,
        outPutFN,
        row.names = FALSE,
        sep = "\t"
    )

    wb <- openxlsx::createWorkbook()

    sheet <- substr(paste0(obj@parameterList$project_id, "_metacore_input_file"), 1, 30)
    openxlsx::addWorksheet(wb, sheet)

    ## Style headers ##
    hs1 <- openxlsx::createStyle(
        fgFill = "#4F81BD",
        halign = "CENTER",
        textDecoration = "Bold",
        border = "Bottom",
        fontColour = "white"
    )

    openxlsx::writeData(wb, 1, dfOutput, startRow = 1, startCol = 1, headerStyle = hs1)

    openxlsx::saveWorkbook(
        wb,
        gsub(".txt", ".xlsx", outPutFN),
        overwrite = TRUE
    )


    ## Done creating Metacore input file                                         ##
    ###############################################################################

    ###############################################################################
    ## Metacore analysis                                                         ##

    ## Open file in excel and save as metacore.input.file.xls (2003)
    # print("Perform enrichment analysis by subsetting data to logFC cut off: 1, padj 0.05")
    ## Select Workflows & Reports
    ## Select Enrichment analysis
    ## Set threshold: Threshold 1 p-value 0.05 direction both
    ## Run analysis
    ## If necessary, repeat with lower theshold
    ## If successful hit Get report button and safe as
    # print(paste0(project.code, ".metacore.results.enrichment.analysis.xls"))

    ## Next do transcription factor target analysis ##
    ## Select One-click Analysis > Transcription Factors
    ## Set FDR threshold to 0.05
    # print(paste0("Export result table as: ", project.code, ".metacore.TF.analysis.", "logFC_nonAligned_vs_aligned"))

    ## Save results as p111.metacore.result.

    ## For selected TF targets, export MC results an curate into project category ##
    ## Select transcription factor of interest (Object name)
    ## Limit selection: Direction: Outgoing Effect Activation Mechanism influence on expression and transcription
    ## regulation >> Aplly >> Build Network
    ## Select additional options
    ## Pre filters Interaction types transcription regulation
    ## Additional options Directions: Downstream
    ## Hit build network
    ## Select all >> File >> Export >> safe as [TFname.mc.targets.xls]


    ## End Module add metacore results                                           ##
    ###############################################################################
    print("Excel output files create and depoisted in project/outputs folder")
}

## Done category enrichments
###############################################################################
###############################################################################
# End createRMDscript                                                         #
###############################################################################

###############################################################################
## Open data frame in Excel                                                  ##

## Function written by Daniel Cook ##
#' @title excel
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
excel <- function(df) {
    f <- paste0(tempdir(), "/", make.names(deparse(substitute(df))), ".", paste0(sample(letters)[1:5], collapse = ""), ".csv")
    write.csv(df, f)
    system(sprintf("open -a 'Microsoft Excel' %s", f))
}

##                                                                           ##
###############################################################################

###############################################################################
## Create Exel Workbook                                                      ##


#' @title createExcelWorkbook
#'
#' @description This function creates an Excel workbook from a list with
#' data.frames. Each item of the list will become a sheet in the Excel
#' output file
#' @param excelList A list of dataframes
#' @param outPutFN A output filepath/filename
#' @import openxlsx
#' @export
#'


createExcelWorkbook <- function(
  excelList,
  outPutFN = "result.table.xlsx"
) {
    ## Check if all names are less than 32 characters ##
    names(excelList) <- sapply(names(excelList), function(x) substr(x, 1, 32))

    ## Make sure all entries are unique - particularly after shortening ##
    if (length(unique(names(excelList))) != length(names(excelList))) {
        names(excelList) <- sapply(names(excelList), function(x) substr(names(excelList), 1, 29))
        names(excelList) <- paste(names(excelList), "_", 1:lenght(names(excelList)))
    }


    wb <- openxlsx::createWorkbook()

    ## Style headers ##
    hs1 <- openxlsx::createStyle(
        fontColour = "#ffffff",
        fgFill = "#000000",
        halign = "CENTER",
        textDecoration = "Bold"
    )

    for (i in 1:length(excelList)) {
        sheet <- names(excelList)[i]
        dfOutput <- data.frame(excelList[[i]])
        openxlsx::addWorksheet(wb, sheet)
        openxlsx::freezePane(wb, sheet, firstActiveRow = 2)
        openxlsx::writeData(wb, sheet = sheet, dfOutput, startRow = 1, startCol = 1, headerStyle = hs1)
    }

    openxlsx::saveWorkbook(
        wb,
        outPutFN,
        overwrite = TRUE
    )

    print(paste0("Excel output files create and depoisted in ", outPutFN))
}
