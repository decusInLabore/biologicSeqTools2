## Done adding annotation                                                    ##
###############################################################################

###############################################################################
## Add FPKM/TPM                                                              ##
#' @title addTPMorFPKMtable
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "addTPMorFPKMtable",
    def = function(obj = "biologic objec",
                   addTPM = TRUE,
                   addFPKM = FALSE) {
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

        if (addFPKM) {
            obj@dfFPKM <- list.tpm.fpkm$df.fpkm
            names(obj@dfFPKM) <- gsub("gene_id", obj@parameterList$primaryAlignmentGeneID, names(obj@dfFPKM))
            names(obj@dfFPKM) <- gsub(".fpkm", "", names(obj@dfFPKM))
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "prepareRSEMcountMatrix",
    def = function(obj = "biologic objec",
                   string.to.be.deleted.in.raw.counts.columns = paste0("X", gsub("/", ".", paste0(obj@parameterList$workdir, "RSEM/Ensembl/")))) {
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
## Function parameters ##
organizeFastqFiles <- function(
  baseMount = 'gsub("boeings/", "", hpc.mount)',
  pathToSeqStorageFolder = "pathToSeqStorageFolder",
  fastqOutputDir = "fastqDir",
  localWorkDir = "localworkdir",
  checkFileExists = TRUE
) {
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

    dfConCat[["R"]] <- ""
    dfConCat[grep("_R1_", as.vector(dfConCat$SRR)), "R"] <- "R1"
    dfConCat[grep("_R2_", as.vector(dfConCat$SRR)), "R"] <- "R2"

    dfConCat[["SRX"]] <- ""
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

    if (length(unique(dfConCat$srrFASTQname)) > length(unique(dfConCat$srxFASTQname))) {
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
## helper function ##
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
    raw.counts <- raw.counts[, unique(df.design$sample.id)]

    # reduce raw.counts table
    # Filtering step was taken out, as DESeq2 does not require it
    raw.counts.filt <- data.matrix(raw.counts)

    ## Transform raw.counts filt to integer ##
    rn <- row.names(raw.counts.filt)
    raw.counts.filt <- apply(
        raw.counts.filt,
        2,
        as.integer
    )

    row.names(raw.counts.filt) <- rn
    return(raw.counts.filt)
}
