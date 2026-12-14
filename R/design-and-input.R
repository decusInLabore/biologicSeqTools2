## Done adding annotation                                                    ##
###############################################################################

###############################################################################
## Add FPKM/TPM                                                              ##
#' Add an RSEM TPM or FPKM table to a bioLOGIC object
#'
#' @description
#' Reads the per-sample RSEM `*.genes.results` files of a project, builds TPM and
#' FPKM tables with [create.tpm.and.fpkm.tables()] and stores one of them in the
#' bioLOGIC object. Used in Part A (project setup) of the bulk RNA-seq workflow
#' after the design (`dfDesign`) and parameter list have been set.
#'
#' @param obj A `bioLOGIC` object. Must have `obj@parameterList$localWorkDir`,
#'   `obj@parameterList$primaryAlignmentGeneID` and `obj@dfDesign$sample.id` set.
#'   The default `"biologic objec"` is a placeholder string and must be replaced.
#' @param addTPM Logical, default `TRUE`. Store the TPM table in slot `dfTPM`.
#'   Only used when `addFPKM` is `FALSE`.
#' @param addFPKM Logical, default `FALSE`. Store the FPKM table in slot `dfFPKM`.
#'   Takes precedence over `addTPM`: if both are `TRUE`, only FPKM is added.
#' @return The modified `bioLOGIC` object. Exactly one of the slots is set:
#'   `dfFPKM` (if `addFPKM`) or `dfTPM` (if `addTPM` and not `addFPKM`); if both
#'   are `FALSE` the object is returned unchanged. The stored data frame has the
#'   gene-ID column (named after `primaryAlignmentGeneID`) followed by one numeric
#'   column per sample, named `<sample.id>_TPM` or `<sample.id>_FPKM`; rows whose
#'   sum over all samples is 0 are removed.
#' @details
#' * Samples are `unique(obj@dfDesign$sample.id)`, in design order.
#' * Input files: `<localWorkDir>RSEM/Ensembl/<sample.id>.genes.results`
#'   (RSEM output with columns `gene_id`, `TPM`, `FPKM`).
#' * `gene_id` is renamed to the value of `primaryAlignmentGeneID`.
#' * The `gsub(".tpm")` / `gsub(".fpkm")` renaming steps are case sensitive and
#'   do not match the upper-case `_TPM` / `_FPKM` suffixes, so the suffixes stay.
#' * The path `<localWorkDir>RSEM/<RSEMcountDataFile>` is built but not used.
#' @section Side effects:
#'   Reads RSEM result files. Prints `"Nothing added."` when both flags are
#'   `FALSE`. No files are written.
#' @note Fails if the design contains only one sample (`rowSums()` on a single
#'   column).
#' @examples
#' \dontrun{
#' Obio <- addTPMorFPKMtable(Obio, addTPM = TRUE, addFPKM = FALSE)
#' head(Obio@dfTPM)
#' }
#' @seealso [create.tpm.and.fpkm.tables()], [prepareRSEMcountMatrix()]
#' @family design and input functions
#' @export
setGeneric(
    name = "addTPMorFPKMtable",
    def = function(obj = "biologic objec",
                   addTPM = TRUE,
                   addFPKM = FALSE) {
        ## NOTE: count.data.file is computed (twice) but never used below.
        count.data.file <- paste0(
            obj@parameterList$localWorkDir,
            "RSEM/",
            obj@parameterList$RSEMcountDataFile
        )

        count.data.file <- paste0(
            obj@parameterList$localWorkDir,
            "RSEM/",
            obj@parameterList$RSEMcountDataFile
        )

        ###############################################################################
        # Prepare TPM and FPKM tables                                                 #
        ###############################################################################
        ## Make sure dfDesign is ordered properly ##
        samples <- as.vector(
            unique(
                obj@dfDesign$sample.id
            )
        )

        files <- paste(
            obj@parameterList$localWorkDir,
            "RSEM/Ensembl/",
            samples,
            ".genes.results",
            sep = ""
        )


        # library(SBwebtools)
        list.tpm.fpkm <- create.tpm.and.fpkm.tables(
            workdir = obj@parameterList$localWorkDir,
            samples = samples,
            files = files
        )

        ## FPKM takes precedence: if addFPKM is TRUE, addTPM is ignored.
        if (addFPKM) {
            obj@dfFPKM <- list.tpm.fpkm$df.fpkm
            names(obj@dfFPKM) <- gsub("gene_id", obj@parameterList$primaryAlignmentGeneID, names(obj@dfFPKM))
            ## Case-sensitive: does not match the '_FPKM' suffix, so names keep it.
            names(obj@dfFPKM) <- gsub(".fpkm", "", names(obj@dfFPKM))
            ## Drop genes with zero signal in all samples (column 1 is the gene ID).
            rSums <- rowSums(obj@dfFPKM[, 2:ncol(obj@dfFPKM)])
            obj@dfFPKM <- obj@dfFPKM[rSums > 0, ]
        } else if (addTPM) {
            obj@dfTPM <- list.tpm.fpkm$df.tpm
            names(obj@dfTPM) <- gsub("gene_id", obj@parameterList$primaryAlignmentGeneID, names(obj@dfTPM))
            names(obj@dfTPM) <- gsub(".tpm", "", names(obj@dfTPM))
            rSums <- rowSums(obj@dfTPM[, 2:ncol(obj@dfTPM)])
            obj@dfTPM <- obj@dfTPM[rSums > 0, ]
        } else {
            print("Nothing added.")
        }
        rm(list.tpm.fpkm)
        return(obj)
    }
)

## Add FPKM/TPM                                                              ##
###############################################################################


###############################################################################
## Add FPKM/TPM                                                              ##
#' Read the RSEM count matrix into a bioLOGIC object
#'
#' @description
#' Reads the RSEM gene-level count matrix of the project, rounds it to integers,
#' orders its columns by the design and stores it in slot `RSEMcountMatrix`.
#' Part A (project setup) of the bulk RNA-seq workflow; the matrix is the input
#' for the DESeq2 analysis.
#'
#' @param obj A `bioLOGIC` object with `obj@parameterList$localWorkDir`,
#'   `obj@parameterList$RSEMcountDataFile` and `obj@dfDesign` set. The default
#'   `"biologic objec"` is a placeholder string and must be replaced.
#' @param string.to.be.deleted.in.raw.counts.columns Character. Regular
#'   expression removed from the count-matrix column names to recover the sample
#'   IDs. Default: `"X"` followed by `<obj@parameterList$workdir>RSEM/Ensembl/`
#'   with `/` replaced by `.` (the form R gives to full-path column headers).
#'   Note the default uses `workdir`, not `localWorkDir`.
#' @return The modified `bioLOGIC` object with slot `RSEMcountMatrix` set to an
#'   integer matrix (genes in rows, row names = gene IDs from the first column of
#'   the file; one column per `unique(obj@dfDesign$sample.id)`).
#' @details
#' * File read: `<localWorkDir>RSEM/<RSEMcountDataFile>` (tab-delimited, header).
#' * All work is done by [readAndPrepareCountMatrix()].
#' @section Side effects:
#'   Reads the count file. No files written, nothing printed.
#' @examples
#' \dontrun{
#' Obio <- prepareRSEMcountMatrix(obj = Obio)
#' dim(Obio@RSEMcountMatrix)
#' }
#' @seealso [readAndPrepareCountMatrix()], [addTPMorFPKMtable()]
#' @family design and input functions
#' @export
setGeneric(
    name = "prepareRSEMcountMatrix",
    def = function(obj = "biologic objec",
                   string.to.be.deleted.in.raw.counts.columns = paste0("X", gsub("/", ".", paste0(obj@parameterList$workdir, "RSEM/Ensembl/")))) {
        ## Default column-name pattern uses parameterList$workdir; the file path uses localWorkDir.
        obj@RSEMcountMatrix <- readAndPrepareCountMatrix(
            count.data.fn = paste0(
                obj@parameterList$localWorkDir,
                "RSEM/",
                obj@parameterList$RSEMcountDataFile
            ),
            string.to.be.deleted.in.raw.counts.columns = string.to.be.deleted.in.raw.counts.columns,
            df.design = obj@dfDesign
        )

        return(obj)
    }
)

## End: createConcatenateFASTQfilesShellScript                               ##
###############################################################################

###############################################################################
## (0b) organizeFastqFiles                                                   ##
## Function parameters ##
#' Collect FASTQ files and decide whether they need concatenating
#'
#' @description
#' Lists all files in one or more sequencing storage folders, derives the target
#' per-sample FASTQ name (`<fastqOutputDir><sampleID>_<R1|R2>.fastq.gz`) and, if
#' several input files map to one target, writes a `concatFASTQfiles.sh` script
#' via [createConcatenateFASTQfilesShellScript()]. Part A (project setup) of the
#' bulk RNA-seq workflow, before alignment.
#'
#' @param baseMount Character. Not used. The default
#'   `'gsub("boeings/", "", hpc.mount)'` is a placeholder string.
#' @param pathToSeqStorageFolder Character vector of folder paths (each ending
#'   in `/`) that contain the raw FASTQ files. Default is a placeholder string.
#' @param fastqOutputDir Character. Directory prefix (ending in `/`) for the
#'   target FASTQ names. Default `"fastqDir"` is a placeholder.
#' @param localWorkDir Character. Directory in which the concatenation script is
#'   written (`setwd()` target). Default `"localworkdir"` is a placeholder.
#' @param checkFileExists Logical, default `TRUE`. Keep only listed paths that
#'   exist on disk.
#' @return A list with two elements:
#'   * `shellScriptVector`: character vector of shell-script lines (`cat`/`mv`
#'     commands) if concatenation is required, otherwise the single string
#'     `"No concatenation required"`.
#'   * `concatenationRequired`: logical.
#' @details
#' * Read number is detected from `_R1_` / `_R2_` in the file path; files with
#'   neither get an empty read tag.
#' * The sample ID is the part of the file name before the first `_`.
#' * Concatenation is required when there are more distinct input files than
#'   distinct target names.
#' * Folder paths are used as regular expressions when stripping them from the
#'   file paths.
#' @section Side effects:
#'   Changes the working directory to `localWorkDir` (not restored) when
#'   concatenation is required, and then writes `concatFASTQfiles.sh` there.
#'   Prints status messages.
#' @examples
#' \dontrun{
#' res <- organizeFastqFiles(
#'     pathToSeqStorageFolder = c("/camp/stp/sequencing/inputs/instruments/fastq/run1/"),
#'     fastqOutputDir = paste0(workdir, "FASTQ_files/"),
#'     localWorkDir = workdir,
#'     checkFileExists = TRUE
#' )
#' res$concatenationRequired
#' }
#' @seealso [createConcatenateFASTQfilesShellScript()],
#'   [createDesignFileCrickASFsamples()]
#' @family design and input functions
#' @export
organizeFastqFiles <- function(
  baseMount = 'gsub("boeings/", "", hpc.mount)',
  pathToSeqStorageFolder = "pathToSeqStorageFolder",
  fastqOutputDir = "fastqDir",
  localWorkDir = "localworkdir",
  checkFileExists = TRUE
) {
    ## Full paths of all files in all storage folders.
    SRR <- unlist(sapply(
        pathToSeqStorageFolder,
        function(x) {
            paste0(
                x, list.files(x)
            )
        }
    ))

    if (checkFileExists) {
        SRR <- unique(SRR[file.exists(SRR)])
    } else {
        SRR <- as.vector(unique(SRR))
    }
    original.NGS <- SRR

    for (i in 1:length(pathToSeqStorageFolder)) {
        ## Folder path is used as a regular expression here.
        original.NGS <- gsub(pathToSeqStorageFolder[i], "", original.NGS)
    }

    original.NGS <- as.vector(
        unique(
            original.NGS
        )
    )

    dfConCat <- data.frame(
        SRR,
        original.NGS,
        stringsAsFactors = FALSE
    )

    ## Read number from the _R1_/_R2_ tag in the Illumina file name.
    dfConCat[["R"]] <- ""
    dfConCat[grep("_R1_", as.vector(dfConCat$SRR)), "R"] <- "R1"
    dfConCat[grep("_R2_", as.vector(dfConCat$SRR)), "R"] <- "R2"

    dfConCat[["SRX"]] <- ""
    ## Target name: <fastqOutputDir><prefix before first '_'>_<R>.fastq.gz
    dfConCat$SRX <- sapply(
        as.vector(dfConCat$original.NGS),
        function(x) {
            unlist(
                strsplit(x, "_")
            )[1]
        }
    )

    dfConCat$SRX <- paste0(
        fastqOutputDir,
        dfConCat$SRX,
        "_",
        dfConCat$R,
        ".fastq.gz"
    )


    srrFASTQname <- dfConCat$SRR
    srxFASTQname <- dfConCat$SRX

    dfConCat <- unique(data.frame(srrFASTQname, srxFASTQname))

    ## If necessary, create concatenation script ##
    shellScriptVector <- as.vector(NULL, mode = "character")

    ## More input files than targets: several lanes/files per sample need cat-ing.
    if (length(unique(dfConCat$srrFASTQname)) > length(unique(dfConCat$srxFASTQname))) {
        ## Working directory is changed and not restored; concatFASTQfiles.sh is written here.
        setwd(localWorkDir)
        tempShellScriptVector <- createConcatenateFASTQfilesShellScript(
            dfConCat = dfConCat
            # paired.end = FALSE
        )
        shellScriptVector <- c(
            shellScriptVector,
            tempShellScriptVector
        )

        print("Remove end of line characters: tr -d '\r' <concatFASTQfiles.sh> conv.concatFASTQfiles.sh")
        concatenationRequired <- TRUE
    } else {
        print("One file per sample - no cocatenation required.")
        concatenationRequired <- FALSE
    }

    if (concatenationRequired) {
        print("Concatenation is required")
    } else {
        shellScriptVector <- "No concatenation required"
    }

    returnList <- list(
        "shellScriptVector" = shellScriptVector,
        "concatenationRequired" = concatenationRequired
    )

    return(returnList)
}

## (0b) organizeFastqFiles                                                   ##
###############################################################################


###############################################################################
## (40) completeDesignBasedOnSampleID()                                      ##
## helper function ##
#' Derive sample groups, dataseries and FASTQ names from sample IDs
#'
#' @description
#' Completes a basic design table by splitting `sample.id` on `_` into
#' `sample.group` and `dataseries`, assigning a colour per dataseries and setting
#' the expected FASTQ file name. Part A (project setup) helper, called by
#' [createDesignFileCrickASFsamples()].
#'
#' @param dfBasedesign Data frame with at least a `sample.id` column of the form
#'   `<dataseries>_<group>_<replicate...>`. An optional `srxFASTQname` column is
#'   renamed to `original.NGS`.
#' @param fastqDir Character, default `""`. Directory prefix for the `NGS` column.
#' @return A data frame (rows re-ordered by `merge()` on `dataseries`) with all
#'   input columns plus `dataseries`, `sample.group`, `dataseries_color` (colours
#'   from the RColorBrewer `YlOrBr` palette, one per dataseries) and `NGS`
#'   (`<fastqDir><sample.id>_R1.fastq.gz`, or `_R2` for rows whose
#'   `original.NGS` contains `R2.fastq.gz`).
#' @details
#' * `sample.group` = first two `_`-separated fields of `sample.id`;
#'   `dataseries` = first field.
#' * IDs with fewer than two fields give a group ending in `_NA`.
#' @section Side effects:
#'   Attaches RColorBrewer with `library()` (RColorBrewer is not declared in
#'   DESCRIPTION).
#' @examples
#' \dontrun{
#' dfDesign <- completeDesignBasedOnSampleID(
#'     dfBasedesign = data.frame(sample.id = c("WT_ctrl_1", "WT_ctrl_2", "KO_ctrl_1")),
#'     fastqDir = "FASTQ_files/"
#' )
#' }
#' @seealso [createDesignFileCrickASFsamples()], [organizeFastqFiles()]
#' @family design and input functions
#' @export
completeDesignBasedOnSampleID <- function(
  dfBasedesign,
  fastqDir = ""
) {
    ## Create sample group ##
    dfBasedesign[["sample.group"]] <- as.vector(
        sapply(
            as.vector(dfBasedesign$sample.id),
            function(x) {
                paste(
                    unlist(
                        strsplit(x, "_")
                    )[c(1:2)],
                    collapse = "_"
                )
            }
        )
    )

    ## Create dataseries ##
    dfBasedesign[["dataseries"]] <- as.vector(sapply(
        dfBasedesign$sample.group,
        function(x) {
            unlist(
                strsplit(x, "_")
            )[1]
        }
    ))

    ## Create dataseries color ##
    library(RColorBrewer)

    nCol <- length(unique(dfBasedesign$dataseries))

    selcol <- colorRampPalette(brewer.pal(9, "YlOrBr"))
    groupCols <- selcol(nCol)

    dfColor <- data.frame(unique(dfBasedesign$dataseries), groupCols)
    names(dfColor) <- c("dataseries", "dataseries_color")

    ## merge() re-orders rows by dataseries.
    dfDesign <- merge(dfBasedesign, dfColor, by.x = "dataseries", by.y = "dataseries")

    ## Set original.NGS ##
    names(dfDesign) <- gsub("srxFASTQname", "original.NGS", names(dfDesign))

    ## Set NGS ##
    dfDesign[["NGS"]] <- paste0(
        fastqDir,
        dfDesign$sample.id,
        "_R1.fastq.gz"
    )

    ## Ensure R1/R2 consistency ##
    if (length(grep("original.NGS", names(dfDesign))) > 0) {
        pos1 <- grep("R2.fastq.gz", dfDesign$original.NGS)
        if (length(pos1) > 0) {
            dfDesign[pos1, "NGS"] <- gsub(
                "R1.fastq.gz",
                "R2.fastq.gz",
                dfDesign[pos1, "NGS"]
            )
        }
    }

    return(dfDesign)
}

## End completeDesignBasedOnSampleID()                                       ##
###############################################################################

###############################################################################
## (0c) createDesignFileCrickASFsamples                                      ##
#' Build a design table for Crick ASF sequencing runs
#'
#' @description
#' Lists the FASTQ files in the Crick Advanced Sequencing Facility (ASF) output
#' folders, matches them to a sample annotation file by ASF sample ID and builds
#' the design table (`dfDesign`) used to create a bioLOGIC project. Part A
#' (project setup) of the bulk RNA-seq workflow.
#'
#' @param pathToSeqStorageFolder Character vector or list of folder paths (each
#'   ending in `/`) with the FASTQ files. Default is a placeholder string.
#' @param FNsampleAnnotation Character. Path to a tab-delimited sample annotation
#'   file with header and at least the columns `sampleID` (ASF ID, the file-name
#'   prefix before the first `_`) and `sample.id`. The default
#'   `'paste0(S4LvariableListing$localWorkDir, "sample.ids.txt")'` is a
#'   placeholder string that must be replaced.
#' @param paired.end Logical. If `TRUE`, R2 files get their own `NGS` name. The
#'   default `"paired.end"` is a placeholder string and causes an error if not
#'   replaced.
#' @param fastqDir Character. Directory prefix for the `NGS` column. Default
#'   `"fastqDir"` is a placeholder.
#' @param baseMount Character, default `""`. Not used.
#' @return A data frame with one row per (annotation row x matching FASTQ file):
#'   the annotation columns, `original.NGS` (full input path), `original.NGS.FN`
#'   (file name), the columns added by [completeDesignBasedOnSampleID()]
#'   (`dataseries`, `sample.group`), `NGS` (`<fastqDir><sample.id>_R1.fastq.gz`
#'   or `_R2`; `""` for files matching neither pattern) and `dataseries_color`
#'   (one RColorBrewer `Set1` colour per `sample.group`, overwriting the
#'   dataseries colours).
#' @details
#' * R1/R2 detection uses the regular expressions `_R1.` and `_R2.` on
#'   `original.NGS`.
#' * Files whose ASF ID is not in the annotation file are dropped (inner merge).
#' @section Side effects:
#'   Reads the annotation file and lists the FASTQ folders. Attaches RColorBrewer
#'   with `library()`.
#' @examples
#' \dontrun{
#' dfDesign <- createDesignFileCrickASFsamples(
#'     pathToSeqStorageFolder = list("/camp/stp/babs/inputs/sequencing/fastq/run1/"),
#'     FNsampleAnnotation = paste0(workdir, "design/sample.annotation.txt"),
#'     paired.end = TRUE,
#'     fastqDir = paste0(workdir, "FASTQ_files/")
#' )
#' }
#' @seealso [completeDesignBasedOnSampleID()], [addDGEcomparisons2DesignFile()],
#'   [organizeFastqFiles()]
#' @family design and input functions
#' @export
createDesignFileCrickASFsamples <- function(
  pathToSeqStorageFolder = "pathToSeqStorageFolder",
  FNsampleAnnotation = 'paste0(
    S4LvariableListing$localWorkDir,
    "sample.ids.txt")',
  paired.end = "paired.end",
  fastqDir = "fastqDir",
  baseMount = ""
) {
    fastqBasefolders <- unlist(pathToSeqStorageFolder)


    original.NGS <- as.vector(NULL, mode = "character")
    original.NGS.FN <- as.vector(NULL, mode = "character")
    ## Collect full paths and bare file names of all FASTQ files.
    for (i in 1:length(fastqBasefolders)) {
        original.NGS <- c(
            original.NGS,
            paste0(
                fastqBasefolders[i],
                list.files(
                    fastqBasefolders[i]
                )
            )
        )

        original.NGS.FN <- c(
            original.NGS.FN,
            paste0(
                list.files(
                    fastqBasefolders[i]
                )
            )
        )
    }


    df.fastq <- data.frame(
        original.NGS,
        original.NGS.FN,
        stringsAsFactors = FALSE
    )

    ## ASF sample ID = file-name prefix before the first '_'.
    df.fastq[["sampleID"]] <- sapply(
        df.fastq$original.NGS.FN,
        function(x) {
            unlist(
                strsplit(
                    x, "_"
                )
            )[1]
        }
    )

    df.sample.ids <- read.delim(
        file = FNsampleAnnotation,
        header = TRUE,
        stringsAsFactors = FALSE
    )

    df.sample.ids <- unique(
        merge(
            df.sample.ids,
            df.fastq,
            by.x = "sampleID",
            by.y = "sampleID"
        )
    )

    dfDesign <- df.sample.ids

    ## sample ids ##
    dfDesign <- completeDesignBasedOnSampleID(
        dfBasedesign = dfDesign,
        fastqDir = fastqDir
    )

    ## Set NGS ##
    ## Overwrite the NGS names set by completeDesignBasedOnSampleID().
    dfDesign[["NGS"]] <- ""


    dfDesign[grep("_R1.", dfDesign$original.NGS), "NGS"] <-
        paste0(
            fastqDir,
            dfDesign[grep("_R1.", dfDesign$original.NGS), "sample.id"],
            "_R1.fastq.gz"
        )

    if (paired.end) {
        dfDesign[grep("_R2.", dfDesign$original.NGS), "NGS"] <-
            paste0(
                fastqDir,
                dfDesign[grep("_R2.", dfDesign$original.NGS), "sample.id"],
                "_R2.fastq.gz"
            )
    }

    ## Set default dataseries colors ##
    library(RColorBrewer)
    selcol <- colorRampPalette(brewer.pal(9, "Set1"))
    sample.groups <- unique(dfDesign$sample.group)
    group.cols <- selcol(length(sample.groups))


    ## One Set1 colour per sample.group; replaces the dataseries colours.
    dfDesign$dataseries_color <- "green"
    for (i in 1:length(sample.groups)) {
        dfDesign[dfDesign$sample.group == sample.groups[i], "dataseries_color"] <- group.cols[i]
    }

    return(dfDesign)
}

## End: 0c createDesignFileCrickASFsamples                                   ##
###############################################################################

###############################################################################
## (0d) addDGEcomparisons2DesignFile                                         ##
#' Add differential-expression comparison columns to a design table
#'
#' @description
#' Adds one `comp_<i>` column per requested comparison to the design table,
#' labelling samples of the two groups with `1_<group1>` and `2_<group2>`. Part A
#' (project setup); the `comp_` columns drive the DESeq2 contrasts in Part B.
#'
#' @param dfDesign Data frame with columns `sample.group` and `sample.id`.
#'   Default `"dfDesign"` is a placeholder string.
#' @param comparisonList Named list; each element is a character vector of
#'   length 2, `c(group1, group2)`, where each entry is matched against
#'   `sample.group` with `grep()`. The default is a placeholder string containing
#'   example code and must be replaced.
#' @return The input data frame with added character columns `comp_1`,
#'   `comp_2`, ... (`"1_<group1>"`, `"2_<group2>"` or `""`), with rows ordered by
#'   `sample.group` then `sample.id`.
#' @details
#' * Matching is by regular expression, so a group name that is a substring of
#'   another group also labels that group; where both patterns match, the second
#'   group label wins.
#' * The names of `comparisonList` are not used; columns are numbered.
#' @section Side effects:
#'   None.
#' @examples
#' \dontrun{
#' dfDesign <- addDGEcomparisons2DesignFile(
#'     dfDesign = dfDesign,
#'     comparisonList = list("KO_vs_WT" = c("KO_ctrl", "WT_ctrl"))
#' )
#' }
#' @seealso [createDesignFileCrickASFsamples()]
#' @family design and input functions
#' @export
addDGEcomparisons2DesignFile <- function(
  dfDesign = "dfDesign",
  comparisonList = 'list(
    "WT_vs_MT" = c("MT_YapTaz", "WT_WT")
)'
) {
    for (i in 1:length(comparisonList)) {
        comparison <- paste0("comp_", i)
        dfDesign[[comparison]] <- ""

        dfDesign[grep(comparisonList[[i]][1], dfDesign$sample.group), comparison] <-
            paste0("1_", comparisonList[[i]][1])

        ## Pattern matching via grep(): where both patterns match, group 2 overwrites group 1.
        dfDesign[grep(comparisonList[[i]][2], dfDesign$sample.group), comparison] <-
            paste0("2_", comparisonList[[i]][2])
    }

    dfDesign <- dfDesign[order(
        # dfDesign$dataseries,
        dfDesign$sample.group,
        dfDesign$sample.id
    ), ]

    return(dfDesign)
}

## End (7b) create createbulkRNASeqAnalysisBashScripts                       ##
###############################################################################

###############################################################################
# (7) Create tpm and fpkm value tables                                        #
###############################################################################
#' Merge RSEM gene results into TPM and FPKM tables
#'
#' @description
#' Reads one RSEM `*.genes.results` file per sample and merges the `TPM` and
#' `FPKM` columns into two wide tables. Helper for [addTPMorFPKMtable()] (Part A,
#' project setup).
#'
#' @param workdir Character. Not used.
#' @param samples Character vector of sample IDs, same order as `files`.
#' @param files Character vector of paths to RSEM `*.genes.results` files
#'   (tab-delimited, columns `gene_id`, `TPM`, `FPKM`).
#' @return A list with elements:
#'   * `df.tpm`: data frame with `gene_id` and numeric columns `<sample>_TPM`.
#'   * `df.fpkm`: data frame with `gene_id` and numeric columns `<sample>_FPKM`.
#'   Rows are the union of all genes (full outer merge, `NA` where missing),
#'   sorted by `gene_id`.
#' @details
#' * Tables are built by successive `merge(..., all = TRUE)` on `gene_id`.
#' * Value columns are converted with `as.numeric()` via `apply()`.
#' @section Side effects:
#'   Reads the RSEM files.
#' @note Fails for a single sample (`apply()` on a one-column selection).
#' @examples
#' \dontrun{
#' samples <- unique(Obio@dfDesign$sample.id)
#' res <- create.tpm.and.fpkm.tables(
#'     workdir = Obio@parameterList$localWorkDir,
#'     samples = samples,
#'     files = paste0(Obio@parameterList$localWorkDir, "RSEM/Ensembl/", samples, ".genes.results")
#' )
#' }
#' @seealso [addTPMorFPKMtable()]
#' @family design and input functions
#' @export
create.tpm.and.fpkm.tables <- function(
  workdir,
  samples,
  files
) {
    for (i in 1:length(files)) {
        df.temp <- read.delim(
            files[i],
            header = TRUE,
            sep = "\t",
            stringsAsFactors = FALSE
        )
        df.temp.tpm <- df.temp[, c("gene_id", "TPM")]
        df.temp.fpkm <- df.temp[, c("gene_id", "FPKM")]
        names(df.temp.tpm)[2] <- paste(
            samples[i],
            names(df.temp.tpm)[2],
            sep = "_"
        )

        names(df.temp.fpkm)[2] <- paste(
            samples[i],
            names(df.temp.fpkm)[2],
            sep = "_"
        )

        ## Grow the wide tables by full outer merge on gene_id.
        if (i > 1) {
            df.tpm <- merge(
                df.tpm,
                df.temp.tpm,
                by.x = "gene_id",
                by.y = "gene_id",
                all = TRUE
            )

            df.fpkm <- merge(
                df.fpkm,
                df.temp.fpkm,
                by.x = "gene_id",
                by.y = "gene_id",
                all = TRUE
            )
        } else {
            df.tpm <- df.temp.tpm
            df.fpkm <- df.temp.fpkm
        }
    }

    ## Make numeric ##
    df.tpm[, grep("TPM", names(df.tpm))] <- apply(df.tpm[, grep("TPM", names(df.tpm))], 2, as.numeric)
    df.fpkm[, grep("FPKM", names(df.fpkm))] <- apply(df.fpkm[, grep("FPKM", names(df.fpkm))], 2, as.numeric)

    list.tpm.fpkm <- list(df.tpm = df.tpm, df.fpkm = df.fpkm)
    return(list.tpm.fpkm)
}

## End of function                                                           ##
###############################################################################

###############################################################################
# (8a) readAndPrepareCountMatrix                                              #
###############################################################################
#' Read and prepare an RSEM count matrix
#'
#' @description
#' Reads a tab-delimited gene x sample count matrix (as produced by the RSEM /
#' nf-core pipelines), rounds counts, cleans the column names to sample IDs and
#' orders the columns by the design. Helper for [prepareRSEMcountMatrix()]
#' (Part A, project setup).
#'
#' @param count.data.fn Character. Path to the count file (first column gene
#'   IDs, then one column per sample). The default
#'   `'paste0(raw.count.dir, "/",count.data.file)'` is a placeholder string.
#' @param string.to.be.deleted.in.raw.counts.columns Character. Regular
#'   expression removed from the column names (after `.genes.results` has been
#'   removed). The default is a placeholder string containing example code.
#' @param df.design Data frame with a `sample.id` column. Default `"dfDesign"` is
#'   a placeholder.
#' @return An integer matrix: row names = gene IDs, columns =
#'   `unique(df.design$sample.id)` in that order.
#' @details
#' * Counts are `round()`ed, then converted with `as.integer()` column-wise;
#'   counts above `.Machine$integer.max` would become `NA`.
#' * No expression filtering is applied (DESeq2 does not require it).
#' * Every design sample must be a column of the cleaned matrix, otherwise the
#'   column selection errors.
#' @section Side effects:
#'   Reads the count file.
#' @note Fails if the file contains a single sample column.
#' @examples
#' \dontrun{
#' m <- readAndPrepareCountMatrix(
#'     count.data.fn = paste0(workdir, "RSEM/count.data.txt"),
#'     string.to.be.deleted.in.raw.counts.columns = "X.camp.stp.babs.working.RSEM.Ensembl.",
#'     df.design = dfDesign
#' )
#' }
#' @seealso [prepareRSEMcountMatrix()]
#' @family design and input functions
#' @export
readAndPrepareCountMatrix <- function(
  count.data.fn = 'paste0(raw.count.dir, "/",count.data.file)',
  string.to.be.deleted.in.raw.counts.columns = 'paste0("X", gsub("/", ".",paste0(workdir, "RSEM/Ensembl/")))',
  df.design = "dfDesign"
) {
    ## Read raw counts file ##
    raw.counts <- read.delim(
        file = count.data.fn,
        header = TRUE,
        stringsAsFactors = FALSE
    )

    rownames(raw.counts) <- raw.counts[, 1]
    raw.counts <- raw.counts[, 2:ncol(raw.counts)]
    raw.counts <- round(raw.counts)
    colnames(raw.counts) <- gsub(
        ".genes.results",
        "",
        colnames(raw.counts)
    )

    colnames(raw.counts) <- gsub(
        string.to.be.deleted.in.raw.counts.columns,
        "",
        colnames(raw.counts)
    )

    ## Reorder raw counts according to df.design ##
    ## Errors if any design sample.id is missing from the cleaned column names.
    raw.counts <- raw.counts[, unique(df.design$sample.id)]

    # reduce raw.counts table
    # Filtering step was taken out, as DESeq2 does not require it
    raw.counts.filt <- data.matrix(raw.counts)

    ## Transform raw.counts filt to integer ##
    rn <- row.names(raw.counts.filt)
    ## Coerce to integer (DESeq2 requires integer counts); values > integer max become NA.
    raw.counts.filt <- apply(
        raw.counts.filt,
        2,
        as.integer
    )

    row.names(raw.counts.filt) <- rn
    return(raw.counts.filt)
}
