## End of function                                                           ##
###############################################################################

#' Write the differential expression result table as text and Excel files
#'
#' @description
#' Part B output step: exports the gene-level result table stored in a bioLOGIC
#' object (`databaseTable` slot) as a tab-delimited text file and an Excel
#' workbook, and writes an additional MetaCore input file (gene id plus logFC /
#' padj columns of all contrasts).
#'
#' @param obj A `bioLOGIC` object. Uses the slots `databaseTable` (needs
#'   `count_cut_off` and `contrast_<i>_...` columns), `dfDesign` (columns
#'   starting with `comp_` define the number of contrasts) and `parameterList`
#'   (`geneIDcolumn`, `primaryAlignmentGeneID`, `outputDir`, `project_id`).
#' @param metaCoreCountFilter Numeric. Rows with `count_cut_off` below this value
#'   are excluded from the MetaCore table. Default `1`.
#' @param customOutputCols Character vector of columns to export instead of the
#'   default selection, or `NULL` (default).
#' @param addedOutputCols Character vector of columns appended to the selection,
#'   or `NULL` (default).
#' @return Invisibly, the character string printed at the end (value of
#'   `print()`). Called for its side effects.
#' @details
#' * Default column selection: gene id column, primary alignment gene id,
#'   `gene_description`, `gene_type`, all `contrast_*`, `norm_counts_*`,
#'   `raw_counts_*` columns, `count_cut_off`, `CoVar`; columns that do not
#'   exist are dropped and duplicate rows removed.
#' * In the column names, `norm_counts_` and `contrast_<i>_`
#'   (i = 1 .. number of `comp_` columns) are removed.
#' * MetaCore table: rows with `count_cut_off >= metaCoreCountFilter`; gene id
#'   column plus `contrast_*` columns without `stat` and `lg10p` columns.
#' @section Side effects:
#'   Writes four files to `parameterList$outputDir`:
#'   `<project_id>.result.table.txt`, `<project_id>.result.table.xlsx`,
#'   `<project_id>.metacore.input.file.txt` and
#'   `<project_id>.metacore.input.file.xlsx` (overwritten if present). Prints a
#'   completion message.
#' @note The MetaCore `.xlsx` file contains the full result table, not the
#'   MetaCore selection written to the `.txt` file. If no `contrast_` column
#'   contains `stat` (or `lg10p`), the MetaCore selection loses all contrast
#'   columns.
#' @examples
#' \dontrun{
#' createAndFormatExcelOutputFiles(
#'     obj = Obio,
#'     metaCoreCountFilter = 1,
#'     customOutputCols = NULL,
#'     addedOutputCols = NULL
#' )
#' }
#' @seealso [createExcelWorkbook()], [excel()]
#' @family Excel output functions
#' @import openxlsx
#' @export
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

    ## Keep only the requested columns that exist in databaseTable
    outCols <- outCols[outCols %in% names(obj@databaseTable)]

    dfOutput <- unique(obj@databaseTable[, outCols])

    ## Rename columns ##
    names(dfOutput) <- gsub("norm_counts_", "", names(dfOutput))
    comparisons <- names(obj@dfDesign)[grep("comp_", names(obj@dfDesign))]

    ## Strip contrast_<i>_ prefixes, i = 1 .. number of comp_ columns in dfDesign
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
    ## If nothing matches, x[-integer(0)] drops ALL columns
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

    ## Writes dfOutput (full result table), not df.metacore, to the metacore workbook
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
#' Open a data frame in Microsoft Excel (macOS)
#'
#' @description
#' Interactive convenience function (written by Daniel Cook): writes a data frame
#' to a temporary CSV file and opens it in Microsoft Excel with the macOS `open`
#' command. Not used by the pipeline templates.
#'
#' @param df data.frame (or object coercible by `write.csv()`) to display. The
#'   expression passed is used to name the temporary file.
#' @return Invisibly, the exit status of the `system()` call (integer).
#' @details
#' * File name: `<tempdir()>/<make.names(expression)>.<5 random letters>.csv`.
#' * The CSV is written with row names.
#' @section Side effects:
#'   Writes a CSV file to `tempdir()` and runs the shell command
#'   `open -a 'Microsoft Excel' <file>`. Uses the random number generator.
#' @note Works only on macOS with Excel installed. The file path is not quoted
#'   in the shell command, so a `tempdir()` containing spaces fails.
#' @examples
#' \dontrun{
#' excel(cars)
#' }
#' @seealso [createExcelWorkbook()]
#' @family Excel output functions
#' @export
excel <- function(df) {
    ## Temporary CSV named after the argument expression plus 5 random letters; opened via the macOS 'open' command
    f <- paste0(tempdir(), "/", make.names(deparse(substitute(df))), ".", paste0(sample(letters)[1:5], collapse = ""), ".csv")
    write.csv(df, f)
    system(sprintf("open -a 'Microsoft Excel' %s", f))
}

##                                                                           ##
###############################################################################

###############################################################################
## Create Exel Workbook                                                      ##


#' Write a list of data frames to one Excel workbook
#'
#' @description
#' Generic output helper used in Part B and the single-cell templates: every
#' element of a named list becomes one worksheet of an `.xlsx` file, with a
#' bold header row and frozen first row.
#'
#' @param excelList Named list of data.frames (or objects coercible with
#'   `data.frame()`). Names become sheet names and are truncated to 32
#'   characters.
#' @param outPutFN Character. Output file path. Default `"result.table.xlsx"`
#'   (in the working directory). An existing file is overwritten.
#' @return Invisibly, the character string printed at the end (value of
#'   `print()`). Called for its side effects.
#' @details
#' * Names are truncated to 32 characters.
#' * For each element: `addWorksheet()`, `freezePane(firstActiveRow = 2)`,
#'   `writeData()` with a white-on-black bold header style.
#' * The workbook is saved with `saveWorkbook(overwrite = TRUE)`.
#' @section Side effects:
#'   Writes `outPutFN`. Prints a completion message.
#' @note Excel allows at most 31 characters in sheet names, so a 32-character
#'   name may be rejected by openxlsx. If two names are identical after
#'   truncation, the de-duplication branch fails (it calls an undefined function
#'   `lenght`). The list must be named.
#' @examples
#' \dontrun{
#' createExcelWorkbook(
#'     excelList = list("DGE_results" = dfResults, "Design" = Obio@@dfDesign),
#'     outPutFN = paste0(Obio@@parameterList$outputDir, "p123.result.tables.xlsx")
#' )
#' }
#' @seealso [createAndFormatExcelOutputFiles()], [excel()]
#' @family Excel output functions
#' @import openxlsx
#' @export
createExcelWorkbook <- function(
  excelList,
  outPutFN = "result.table.xlsx"
) {
    ## Check if all names are less than 32 characters ##
    ## Excel allows 31 characters in sheet names; 32 are kept here
    names(excelList) <- sapply(names(excelList), function(x) substr(x, 1, 32))

    ## Make sure all entries are unique - particularly after shortening ##
    if (length(unique(names(excelList))) != length(names(excelList))) {
        ## This branch fails: 'lenght' (next line) is not a function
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
