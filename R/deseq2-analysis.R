###############################################################################
## Create dds base object                                                    ##
#' Create and fit the project-wide DESeq2 object
#'
#' @description
#' Builds a [DESeq2::DESeqDataSet] from the RSEM raw-count matrix and the sample
#' design stored in a bioLOGIC object, fits it with [DESeq2::DESeq()] (Wald test,
#' no beta prior) and stores the rounded (normalised) count table. Part B
#' analysis: the fitted object in `ObjDds` is the input for [addCoVar()],
#' [doPCA()] and [doLinearFittings()].
#'
#' @param obj A `bioLOGIC` object. Needs `RSEMcountMatrix` (raw counts, columns
#'   named by `sample.id`), `dfDesign` and `parameterList$parallelProcessing`
#'   (logical, passed to [DESeq2::DESeq()]).
#' @param saveDEseq2output Logical, default `FALSE`. If `TRUE` the normalised
#'   count table (before removal of all-zero rows) is written to
#'   `parameterList$reportTableDir`.
#' @return The modified `bioLOGIC` object:
#'   * `ObjDds`: fitted `DESeqDataSet` (design `~condition` with
#'     `condition = sample.group`, or `~replicate` in batch mode).
#'   * `DESeqNormReadCountsTable`: data.frame of `round(counts(dds, normalized =
#'     DESeq2ToBeNormalized))`, genes in rows, samples in columns, rows whose
#'     counts are all zero removed.
#'   * `documentationVector`: one sentence describing the DESeq2 parameters is
#'     appended.
#'   * `parameterList$batchMode` is set to `FALSE` and
#'     `parameterList$DESeq2ToBeNormalized` to `TRUE` if they were unset.
#' @details
#' * `colData` is built from the unique `sample.id`/`sample.group` rows of
#'   `dfDesign` (plus `replicate` when `parameterList$batchMode` is `TRUE`);
#'   `sample.group` is renamed `condition` and converted to a factor.
#' * In batch mode the design is `~replicate` only; `condition` is in
#'   `colData` but not in the design.
#' * Counts are taken from `RSEMcountMatrix[, sample.id]`, so every sample ID
#'   must be a column of the count matrix.
#' * Counts are normalised with DESeq2 size factors when
#'   `parameterList$DESeq2ToBeNormalized` is `TRUE` (default), otherwise raw
#'   counts are kept (for matrices that are already normalised).
#' @section Side effects:
#'   Attaches DESeq2 with `library(DESeq2)`. Writes
#'   `<reportTableDir>DESeq2.normalized.counts.all.samples.txt` (tab-separated,
#'   with row names) when `saveDEseq2output = TRUE`. DESeq2 progress messages
#'   are printed.
#' @note The code reads `parameterList$DESeq2ToBeNormalize` (no final "d"),
#'   which works only because `$` partially matches list names.
#' @examples
#' \dontrun{
#' Obio <- createDdsObject(Obio)
#' head(Obio@DESeqNormReadCountsTable)
#' }
#' @seealso [addCoVar()], [doPCA()], [DGEanalysis()], [add2vec()]
#' @family DESeq2 analysis functions
#' @import DESeq2
#' @export
setGeneric(
    name = "createDdsObject",
    def = function(obj, saveDEseq2output = FALSE) {
        library(DESeq2)

        ## Default to non-batch mode when batchMode was never set
        if (length(obj@parameterList$batchMode) == 0) {
            obj@parameterList$batchMode <- FALSE
        }

        ## Batch mode: design is ~replicate only (condition is in colData but not in the design)
        if (obj@parameterList$batchMode) {
            colData <- unique(obj@dfDesign[, c("sample.id", "sample.group", "replicate")])
            rownames(colData) <- as.vector(colData$sample.id)
            colData$sample.id <- NULL
            colnames(colData)[1] <- "condition"
            colData$condition <- as.factor(colData$condition)
            colData$replicate <- as.factor(colData$replicate)


            obj@ObjDds <- DESeqDataSetFromMatrix(
                countData = obj@RSEMcountMatrix[, row.names(colData)],
                colData   = colData,
                design    = ~replicate
            )
        } else {
            colData <- unique(obj@dfDesign[, c("sample.id", "sample.group")])
            rownames(colData) <- as.vector(colData$sample.id)
            colData$sample.id <- NULL
            colnames(colData)[1] <- "condition"
            colData$condition <- as.factor(colData$condition)

            obj@ObjDds <- DESeqDataSetFromMatrix(
                countData = obj@RSEMcountMatrix[, row.names(colData)],
                colData   = colData,
                design    = ~condition
            )
        }

        obj <- add2vec(
            obj = obj,
            slot_name = "documentationVector",
            value = 'DESeq2 Paramteters: test="Wald"; betaPrior=FALSE.'
        )

        obj@ObjDds <- DESeq(
            obj@ObjDds,
            test = "Wald",
            betaPrior = FALSE,
            parallel = obj@parameterList$parallelProcessing
        )

        ## Extract norm counts ##
        ## RSEM-generate-matrix produces a raw-count matrix
        if (length(obj@parameterList$DESeq2ToBeNormalized) == 0) {
            obj@parameterList$DESeq2ToBeNormalized <- TRUE
        }

        ## NB: 'DESeq2ToBeNormalize' (no final d) below works only via partial matching of $ on lists
        obj@DESeqNormReadCountsTable <- data.frame(
            round(
                counts(
                    obj@ObjDds,
                    normalized = obj@parameterList$DESeq2ToBeNormalize
                )
            )
        )

        ## Save to file
        if (saveDEseq2output) {
            FN <- paste0(
                obj@parameterList$reportTableDir,
                "DESeq2.normalized.counts.all.samples.txt"
            )

            write.table(
                obj@DESeqNormReadCountsTable,
                FN,
                sep = "\t"
            )
        }

        # Remove all rows 0 counts for all samples from df.normCounts
        obj@DESeqNormReadCountsTable <- obj@DESeqNormReadCountsTable[rowSums(obj@DESeqNormReadCountsTable) != 0, ]
        return(obj)
    }
)


###############################################################################
## Method Determine row variability                                          ##
#' Compute per-gene variability statistics
#'
#' @description
#' Calculates, for every gene, the average count per sample, the coefficient of
#' variation (sd/mean) and the DESeq2 row variance of the rlog/VST-transformed
#' counts, and flags genes above an average-count cut-off. Part B analysis; the
#' table is used to select variable genes for heatmaps and PCA.
#'
#' @param obj A `bioLOGIC` object with a fitted `ObjDds` (see
#'   [createDdsObject()]), `dfDesign` and
#'   `parameterList$primaryAlignmentGeneID`.
#' @param avgCountCutOffperSample Numeric, default `0`. Genes whose average
#'   count per sample is `>=` this value are flagged `"+"` in the selection
#'   column.
#' @param selectionColName Character, default `"aboveCutOff"`. Name of the
#'   flag column.
#' @param dfBaseData Numeric data.frame or matrix of counts (genes in rows,
#'   gene IDs as row names). The default `"Obio@DESeqNormReadCountsTable"` is
#'   a placeholder string that must be replaced by the actual table, e.g.
#'   `Obio@DESeqNormReadCountsTable`.
#' @param rowNameID Character. Name of the gene ID column in the result. The
#'   default `"obj@parameterList$primaryAlignmentGeneID"` is a placeholder
#'   string that must be replaced; it must equal
#'   `obj@parameterList$primaryAlignmentGeneID` (see Note).
#' @return The modified `bioLOGIC` object with
#'   `obj@dataTableList[["dfRowVar"]]` set to a data.frame with columns
#'   `<rowNameID>`, `avgCountsPerGenePerSample` (rowSums/ncol, rounded to 3
#'   digits), `CoVar`, `<selectionColName>` (`"+"` or `""`) and `DEseq2RV`.
#'   Rows are ordered by `<rowNameID>` (set by the final `merge()`).
#' @details
#' * CoVar is `sd(x) / mean(x)` per row (`apply()` over rows); infinite values
#'   are replaced by the largest finite CoVar. NA values after the first merge
#'   are set to 0.
#' * `DEseq2RV` is `rowVars(assay(rld))` where `rld` is
#'   [DESeq2::rlog()] of `ObjDds`, or
#'   [DESeq2::varianceStabilizingTransformation()] if there are more than 50
#'   samples.
#' * Only genes present in both `dfBaseData` and `ObjDds` are kept (inner
#'   merges).
#' @section Side effects:
#'   The rlog/VST transformation is computed once per `ObjDds` and reused by
#'   [addCoVar()], [doPCA()], [doLinearFittings()] and [createSampleDendrogram()].
#'   Attaches DESeq2 with `library(DESeq2)`. `rowVars()` is found on the search
#'   path (attached with DESeq2's dependencies).
#' @note `dfBaseData` must not contain all-zero rows: their CoVar is `NaN` and
#'   the replacement of infinite values then fails. The DESeq2 block always
#'   runs (an S4 slot is never `NULL`). The gene IDs are looked up through a
#'   variable named after `rowNameID`, so `rowNameID` must equal
#'   `parameterList$primaryAlignmentGeneID`.
#' @examples
#' \dontrun{
#' Obio <- addCoVar(
#'     obj = Obio,
#'     avgCountCutOffperSample = 0,
#'     selectionColName = "aboveCutOff",
#'     dfBaseData = Obio@DESeqNormReadCountsTable,
#'     rowNameID = Obio@parameterList$primaryAlignmentGeneID
#' )
#' head(Obio@dataTableList[["dfRowVar"]])
#' }
#' @seealso [createDdsObject()], [doPCA()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "addCoVar",
    def = function(obj,
                   avgCountCutOffperSample = 0,
                   selectionColName = "aboveCutOff",
                   dfBaseData = "Obio@DESeqNormReadCountsTable",
                   rowNameID = "obj@parameterList$primaryAlignmentGeneID"
                   # options: "DEseq2RV" or "CoVar"
    ) {
        ###########################################################################
        ## Calculate average row value per sample                                ##
        avgCountsPerGenePerSample <- round(
            rowSums(dfBaseData) / ncol(dfBaseData), 3
        )

        dfCountCutOff <- data.frame(avgCountsPerGenePerSample, names(avgCountsPerGenePerSample))

        names(dfCountCutOff) <- c("avgCountsPerGenePerSample", rowNameID)

        #########################################################################
        ## Calculate coefficient of variation                                  ##
        dfCoVar <- dfBaseData

        ## Remove all zero rows ##


        dfCoVar["CoVar"] <- apply(
            dfCoVar,
            1,
            function(x) sd(x) / mean(x)
        )

        ## Inf CoVar (mean 0) -> largest finite value; NaN (all-zero rows) makes this assignment error
        dfCoVar[dfCoVar$CoVar == Inf, "CoVar"] <- max(dfCoVar[dfCoVar$CoVar < Inf, "CoVar"])
        dfCoVar[[rowNameID]] <- row.names(dfCoVar)
        dfCoVar <- dfCoVar[, c(rowNameID, "CoVar")]
        dfRv <- merge(
            dfCountCutOff,
            dfCoVar,
            by.x = rowNameID,
            by.y = rowNameID
        )
        dfRv[is.na(dfRv)] <- 0

        dfRv <- dfRv[order(dfRv$CoVar, decreasing = T), ]

        ## Done calculating coefficietn of variation                           ##
        #########################################################################

        #########################################################################
        ## Selection column                                                    ##
        dfRv[[selectionColName]] <- ""
        dfRv[dfRv$avgCountsPerGenePerSample >= avgCountCutOffperSample, selectionColName] <- "+"
        ## Done adding selection Column                                        ##
        #########################################################################

        #########################################################################
        ## Determine DESEQ2 variation estimate                                 ##
        ## Always TRUE: an S4 slot of class DESeqDataSet is never NULL, so rlog/VST always runs
        if (!is.null(obj@ObjDds)) {
            library(DESeq2)
            ## rlog is slow for many samples; VST is used above 50 samples
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- .bstTransform(obj@ObjDds, "vst")
            } else {
                rld <- .bstTransform(obj@ObjDds, "rlog")
            }

            #########################################################################
            ## Create row variance df                                              ##

            # Rowvars definition https://www.rdocumentation.org/packages/metaMA/versions/3.1.2/topics/rowVars

            DEseq2RV <- rowVars(assay(rld))
            ## Creates a local variable named after the value of rowNameID; get() below only finds it if rowNameID equals parameterList$primaryAlignmentGeneID
            assign(rowNameID, names(rld))

            dfRvAdd <- data.frame(
                DEseq2RV,
                get(obj@parameterList$primaryAlignmentGeneID)
            )
            names(dfRvAdd) <- c("DEseq2RV", rowNameID)

            ## merge() re-sorts by rowNameID, so the CoVar ordering above is not kept
            dfRv <- merge(
                dfRv,
                dfRvAdd,
                by.x = rowNameID,
                by.y = rowNameID
            )
        } # End deseq2 object


        ## Done with DESEQ2                                                    ##
        #########################################################################

        #########################################################################
        ## Add results to object                                               ##
        obj@dataTableList[["dfRowVar"]] <- dfRv
        ## Done                                                                ##
        #########################################################################
        return(obj)
    }
)

## Done Method determine row variability                                   ##
#############################################################################


###############################################################################
## PCA Method                                                                ##
#' Principal component analysis of the transformed counts
#'
#' @description
#' Runs a PCA on the rlog/VST-transformed counts of the most variable genes,
#' stores the sample coordinates and, for each requested dimension, regresses
#' the PC scores on every selected gene to obtain per-gene loading statistics.
#' Part B analysis; results feed the PCA plots and the database tables.
#'
#' @param obj A `bioLOGIC` object with fitted `ObjDds`, `dfDesign`,
#'   `parameterList$batchMode` (logical, must be set) and
#'   `parameterList$primaryAlignmentGeneID`.
#' @param Ntop4pca Integer, default `500`. Number of genes with the highest
#'   row variance used for the PCA when `pcaSelectionVec` is `NULL`.
#' @param avgCountCutOffperSample Numeric, default `0`. Not used.
#' @param pcaSelectionVec Character vector of gene IDs (row names of
#'   `ObjDds`) to use instead of the top-variance genes. Default `NULL`.
#' @param pcaDimensionsToInvestigate Integer vector, default `c(1:5)`. Principal
#'   components for which per-gene loadings are computed.
#' @return The modified `bioLOGIC` object:
#'   * `dfPCA`: data.frame with `sample_id`, `sample_group` and `PC1` ... `PCn`
#'     (dots in names replaced by `_`), ordered by `sample_id`.
#'   * `PCApercentVar`: fraction of variance per component.
#'   * `dataTableList[["Ntop4pcaGeneSelection"]]`: selected gene IDs (only if
#'     `pcaSelectionVec` was `NULL`).
#'   * `dfPCAgenes`: one row per gene with, for each dimension `d`, columns
#'     `p.value.PCAd`, `contrast_P_PCA_estimatePCAd`, `intercept_PCAd`,
#'     `r2_PCAd`, `contrast_P_padj_PCAd` (BH) and `contrast_P_lg10p_PCAd`,
#'     plus the gene ID column.
#'   * `plotCollection`: `"PCAd_PCA_fitting"` plots added by
#'     `createPCAloadingPlots()`.
#' @details
#' * Transformation: [DESeq2::rlog()] for up to 50 samples, otherwise
#'   [DESeq2::varianceStabilizingTransformation()].
#' * Sample PCA: `prcomp(t(assay(rld)[genes, ]))` (centred, not scaled).
#' * Loadings: a second PCA on the scaled matrix is computed; for each gene a
#'   linear model `PC score ~ gene expression` across samples gives p-value,
#'   estimate, intercept and R squared. p-values are BH-adjusted per
#'   dimension.
#' * Gene IDs in `dfPCAgenes` pass through `data.frame()` and are therefore
#'   modified by `make.names()` (e.g. a leading digit gains an `X`).
#' @section Side effects:
#'   The rlog/VST transformation is computed once per `ObjDds` and reused by
#'   [addCoVar()], [doPCA()], [doLinearFittings()] and [createSampleDendrogram()].
#'   Attaches limma with `library(limma)` in batch mode. Prints one progress
#'   line per dimension. `createPCAloadingPlots()` attaches ggplot2.
#' @note With `parameterList$batchMode = TRUE` the function stops with an
#'   error (`pcaGenes` is never created in that branch). `PCApercentVar` is
#'   only set in non-batch mode.
#' @examples
#' \dontrun{
#' Obio <- doPCA(Obio, Ntop4pca = 500, pcaDimensionsToInvestigate = 1:5)
#' head(Obio@dfPCA)
#' }
#' @seealso [createDdsObject()], [addCoVar()], [doLinearFittings()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "doPCA",
    def = function(obj,
                   Ntop4pca = 500,
                   avgCountCutOffperSample = 0,
                   pcaSelectionVec = NULL,
                   pcaDimensionsToInvestigate = c(1:5)) {
        # if (!dir.exists(obj@parameterList$DEseq2Dir)){
        #     dir.create(obj@parameterList$DEseq2Dir)
        # }

        # setwd(obj@parameterList$DEseq2Dir)

        ## batchMode must be TRUE/FALSE; the batch branch never creates pcaGenes/dfBase and errors further down
        if (obj@parameterList$batchMode) {
            library(limma)

            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                mPCA <- removeBatchEffect(assay(.bstTransform(obj@ObjDds, "vst")), obj@ObjDds$replicate)
            } else {
                mPCA <- removeBatchEffect(assay(.bstTransform(obj@ObjDds, "rlog")), obj@ObjDds$replicate)
            }


            pca <- prcomp(t(mPCA))

            # rld <- rlog(ddsPCA, blind=FALSE)
        } else {
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- .bstTransform(obj@ObjDds, "vst")
            } else {
                rld <- .bstTransform(obj@ObjDds, "rlog")
            }

            ## Row variance of transformed counts; top Ntop4pca genes are used unless pcaSelectionVec is given
            rv <- rowVars(assay(rld))

            ## Added variable genes table
            if (is.null(pcaSelectionVec)) {
                select <- order(rv, decreasing = TRUE)[seq_len(Ntop4pca)]
                obj@dataTableList[["Ntop4pcaGeneSelection"]] <- row.names(assay(rld)[select, ])
                pcaSelectionVec <- row.names(assay(rld)[select, ])
            }

            pca <- prcomp(t(assay(rld)[pcaSelectionVec, ]))

            obj@PCApercentVar <- pca$sdev^2 / sum(pca$sdev^2)

            ## Add percent variation plot ##
            ## df (percent variation per PC) is only used by the commented-out plot
            PercentVariation <- round(100 * obj@PCApercentVar, 1)
            PCdimension <- paste0("PC", 1:length(PercentVariation))
            df <- data.frame(
                PercentVariation,
                PCdimension
            )
            df <- df[df$PercentVariation > 0, ]

            # library(ggplot2)
            # obj@plotCollection[["PCAvariationPerDimensionO"]] <- ggplot(df, aes(PCdimension, PercentVariation)) + geom_col() + scale_x_discrete(limits=PCdimension) +  theme(
            #     axis.text.y   = element_text(size=8),
            #     axis.text.x   = element_text(size=8),
            #     axis.title.y  = element_text(size=8),
            #     axis.title.x  = element_text(size=8),
            #     axis.line = element_line(colour = "black"),
            #     panel.border = element_rect(colour = "black", fill=NA, size=1),
            #     plot.title = element_text(hjust = 0.5, size = 12)
            # )

            # pcaFN <- "pca.table.txt"
            # fn = paste("PCA_plot.sample.groups.normalized.counts.png", sep="")
            # png(fn, type="cairo")
            # dev.off()

            ## Adding gene annotations ##
            dfBase <- assay(rld)[pcaSelectionVec, ]

            dfBase <- t(dfBase)
            ## Scaled PCA; its sample scores are the response in the per-gene loading regressions below
            pcaGenes <- prcomp(scale(dfBase))
        }

        df.design.pca <- unique(obj@dfDesign[, c("sample.id", "sample.group")])
        df.pca <- data.frame(pca$x)
        df.pca[["sample.id"]] <- row.names(df.pca)

        df.pca <- merge(
            df.design.pca,
            df.pca,
            by.x = "sample.id",
            by.y = "sample.id"
        )

        df.pca <- df.pca[order(df.pca$sample.id), ]
        names(df.pca) <- gsub("[.]", "_", names(df.pca))

        obj@dfPCA <- df.pca

        ## Add plot ##
        # tryCatch({
        #     obj@plotCollection[["PCAd1d2plot"]] <- plotPCA(
        #         rld,
        #         ntop = Ntop4pca
        #     )
        # },
        # error = function(c) "Plot error",
        # warning = function(c) "warning",
        # message = function(c) "message"
        #
        # )

        ###########################################################################
        ## Get loadings ##                                                       ##
        ## Loadings for the first principal component##
        ## dfPcaGenes and dfLoad are computed but not used further
        dfPcaGenes <- data.frame(pcaGenes$x)
        dfPcaGenes[[obj@parameterList$primaryAlignmentGeneID]] <- row.names(dfPcaGenes)

        dfLoad <- pcaGenes$rotation
        dfLoad <- t(dfLoad)

        ## data.frame() applies make.names() to gene IDs (e.g. leading digits get an X prefix)
        dfBase <- data.frame(dfBase)

        #######################################################################
        ## helper function                                                   ##

        determinePCAloadings <- function(lmFitDim = "lmFitDim",
                                         dfBase = "dfBase",
                                         primary.alignment.gene.id = "primary.alignment.gene.id") {
            ## One lm() per gene: PC score ~ gene expression across samples; rows grown with rbind()
            resRows <- vector("list", ncol(dfBase))
            for (i in 1:ncol(dfBase)) {
                corVar <- names(dfBase)[i]
                regression_formula <- as.formula(paste0("pcaGenes$x[,", lmFitDim, "]~", corVar))
                fit <- lm(regression_formula, data = dfBase)
                ## summary() is computed once per fit (it was evaluated four times)
                sumFit <- summary(fit)
                p.value <- sumFit$coefficients[corVar, "Pr(>|t|)"]
                estimate <- sumFit$coefficients[corVar, "Estimate"]
                intercept <- sumFit$coefficients[grep("Intercept", row.names(sumFit$coefficients)), "Estimate"]
                rsquared <- sumFit$r.squared

                new.row <- data.frame(p.value, estimate, intercept, rsquared)

                row.names(new.row) <- corVar
                ## rows are collected in a list and bound once after the loop
                ## (growing dfRes with rbind() copied it on every iteration)
                resRows[[i]] <- new.row
            }
            dfRes <- do.call(rbind, resRows)

            dfRes <- dfRes[order(dfRes$p.value, decreasing = FALSE), ]
            dfRes[["padj"]] <- p.adjust(dfRes$p.value, method = "BH")
            names(dfRes) <- paste0(names(dfRes), ".PCA", lmFitDim)
            dfRes[[primary.alignment.gene.id]] <- row.names(dfRes)


            ## Add log10p column ##
            padj <- names(dfRes)[grep("padj", names(dfRes))]
            lg10p <- gsub("padj", "lg10p", padj)

            for (z in 1:length(padj)) {
                ## NB: tests padj[i] with the outer gene index i, not z; the TRUE branch uses an undefined 'res' and is only reached with a single gene
                preprocess <- as.numeric(dfRes[, padj[z]])

                if (length(grep("padj", padj[i])) > 0) {
                    preprocess <- as.numeric(res[, padj[z]])
                    minNum <- min(preprocess[preprocess != 0])
                    preprocess[preprocess == 0] <- minNum
                } else {
                    preprocess <- as.numeric(dfRes[, padj[z]])
                }

                temp <- -1 * log10(preprocess)
                # temp[temp >= 50] = 50
                dfRes[, lg10p[z]] <- temp
            }
            ## Done adding log10p ##

            return(dfRes)
        }

        ## helper function                                                   ##
        #######################################################################

        ## Merge the per-dimension loading tables by gene ID
        for (l in 1:length(pcaDimensionsToInvestigate)) {
            dfTemp <- determinePCAloadings(
                lmFitDim = pcaDimensionsToInvestigate[l],
                dfBase = dfBase,
                primary.alignment.gene.id = obj@parameterList$primaryAlignmentGeneID
            )

            if (l == 1) {
                dfAll <- dfTemp
            } else {
                dfAll <- merge(
                    dfAll,
                    dfTemp,
                    by.x = obj@parameterList$primaryAlignmentGeneID,
                    by.y = obj@parameterList$primaryAlignmentGeneID
                )
            }
            print(paste0(l, " dimensions out of ", length(pcaDimensionsToInvestigate), " processed."))
        }

        names(dfAll) <- gsub("intercept.PCA", "intercept_PCA", names(dfAll))
        names(dfAll) <- gsub("estimate.PCA", "contrast_P_PCA_estimatePCA", names(dfAll))
        names(dfAll) <- gsub("padj.PCA", "contrast_P_padj_PCA", names(dfAll))
        names(dfAll) <- gsub("lg10p.PCA", "contrast_P_lg10p_PCA", names(dfAll))
        names(dfAll) <- gsub("rsquared.PCA", "r2_PCA", names(dfAll))

        obj@dfPCAgenes <- dfAll

        ## Adding plots ##
        ## Adds '<PCAn>_PCA_fitting' ggplots to obj@plotCollection
        obj <- createPCAloadingPlots(obj)

        return(obj)
    }
)

## Done with pca method                                                      ##
###############################################################################


###############################################################################
## PCA Method                                                                ##
#' Associate principal components with design covariates
#'
#' @description
#' Runs a PCA on the transformed counts of the most variable genes and tests
#' each principal component for association with design covariates by linear
#' regression. Part B analysis (covariate diagnostics). The result is not
#' stored: the plot step is commented out and the object is returned unchanged.
#'
#' @param obj A `bioLOGIC` object with fitted `ObjDds` and `dfDesign`.
#' @param designColSelector Character vector of `dfDesign` column names to test
#'   as covariates; `"sample.id"` is added automatically. The default `""`
#'   selects a non-existent column and causes an error, so real column names
#'   must be given.
#' @param mode Character, default `"independentVariation"`: one joint model
#'   per component with all covariates, p-values from `drop1(test = "F")`. Any
#'   other value means `"dependentVariation"`: a separate model per component
#'   and covariate.
#' @param Ntop4pca Integer, default `500`. Number of most variable genes used
#'   for the PCA.
#' @param plotname Character, default `"plotname"`. Not used (name of the
#'   commented-out plot).
#' @return The input `bioLOGIC` object, unchanged.
#' @details
#' * Transformation: [DESeq2::rlog()] for up to 50 samples, otherwise
#'   [DESeq2::varianceStabilizingTransformation()]; PCA with
#'   `prcomp(center = TRUE, scale = FALSE)`.
#' * A p-value table (component x covariate) is built for components 1 to
#'   n_samples - 1 and reshaped to long format, then discarded.
#' * In `"dependentVariation"` mode covariates with a single value in
#'   `dfDesign` are skipped.
#' @section Side effects:
#'   The rlog/VST transformation is computed once per `ObjDds` and reused by
#'   [addCoVar()], [doPCA()], [doLinearFittings()] and [createSampleDendrogram()].
#'   Attaches gplots, RColorBrewer, lattice, genefilter, tidyr and ggplot2
#'   with `library()`. Runs rlog/VST, which can be slow.
#' @examples
#' \dontrun{
#' Obio <- doLinearFittings(
#'     Obio,
#'     designColSelector = c("sample.group", "replicate"),
#'     mode = "independentVariation"
#' )
#' }
#' @seealso [doPCA()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "doLinearFittings",
    def = function(obj,
                   designColSelector = "",
                   mode = "independentVariation", ## "independentVariation" or "dependentVariation"
                   Ntop4pca = 500,
                   plotname = "plotname") {
        ##
        ###########################################################################
        ## Create PCA table for database                                         ##
        ## Packages are attached on every call (search path side effect)
        library(gplots)
        library(RColorBrewer)
        library(lattice)
        library(genefilter)


        ###########################################################################
        ## Create variation estimation                                           ##

        library(tidyr)
        library(ggplot2)

        ## With the default '' a non-existent column is selected below and the call fails
        designColSelector <- unique(c(designColSelector, "sample.id"))

        if (length(unique(obj@dfDesign$sample.id)) > 50) {
            rld <- .bstTransform(obj@ObjDds, "vst")
        } else {
            rld <- .bstTransform(obj@ObjDds, "rlog")
        }
        rv <- rowVars(assay(rld))

        ## Select most variable genes
        select <- order(rv, decreasing = TRUE)[seq_len(Ntop4pca)]
        dfTemp <- t(assay(rld)[select, ])

        pc <- prcomp(dfTemp, center = TRUE, scale = FALSE)

        colDatMin <- unique(obj@dfDesign[, designColSelector])
        rownames(colDatMin) <- as.vector(colDatMin$sample.id)

        colDatMin$sample.id <- NULL
        # colnames(colData)[1] = "condition"


        ## Empty result frame: one row per principal component (n samples - 1), one NA column per covariate
        covar_PC_frame <- rbind(
            data.frame(
                Component = 1:(nrow(pc$x) - 1),
                spread(
                    data.frame(
                        v = names(colDatMin),
                        val = NA_real_
                    ),
                    key = v,
                    value = val
                )
            )
        )

        if (mode == "independentVariation") {
            covar_PC_frame <- covar_PC_frame[c("Component", names(colDatMin))]
            for (i in 1:nrow(covar_PC_frame)) {
                ## old code from gavin below ##
                ## Joint model of all covariates; drop1() F-test p-value per covariate
                fit <- lm(pc$x[, i] ~ ., data = colDatMin)
                covar_PC_frame[i, -1] <- drop1(fit, test = "F")[names(covar_PC_frame)[-1], "Pr(>F)"]

                ## replaced 25032019 ##
                # Fit each variable individually @
            }
        } else {
            mode <- "dependentVariation"
            ## Do fitting individually ##
            ## Check that all selVec entries exist
            fitVars <- names(covar_PC_frame)
            fitVars <- fitVars[fitVars != "Component"]
            covar_PC_frame <- covar_PC_frame[c("Component", names(colDatMin))]


            for (i in 1:nrow(covar_PC_frame)) {
                ## old code from gavin below ##
                ## Separate single-covariate model per PC; single-level covariates are skipped (stay NA)
                for (j in 1:length(fitVars)) {
                    corVar <- fitVars[j]

                    if (length(unique(obj@dfDesign[, corVar])) > 1) {
                        pcDim <- paste0("pc$x[,", i, "]")
                        regressionFormula <- as.formula(paste(pcDim, corVar, sep = "~"))
                        fit <- lm(regressionFormula, data = colDatMin)
                        pVal <- as.vector(summary(fit)$coefficients[, 4][2])
                        covar_PC_frame[i, corVar] <- pVal
                    }
                }
            }
        }

        ## Create plot ##

        ## Long format for the (commented-out) plot; plotFrame and covar_PC_frame are discarded and obj is returned unchanged
        plotFrame <- gather(covar_PC_frame, key = Covariate, value = p, -Component)
        plotFrame <- plotFrame[order(plotFrame$Component, decreasing = FALSE), ]

        if (nrow(plotFrame) > 20) {
            plotFrame <- plotFrame[1:(length(names(colDatMin)) * 20), ]
        }

        ## Cut to 10 dimensions ##

        # obj@plotCollection[[plotname]] <- ggplot(
        #     plotFrame,
        #     aes(x=Component, y=Covariate, fill=-log10(p))) +
        #     geom_raster() +
        #     scale_fill_gradient(low="grey90", high="red") +
        #     theme_classic() +
        #     coord_fixed() +
        #     scale_x_continuous( labels = unique(plotFrame$Component), breaks = unique(plotFrame$Component)
        # )

        return(obj)
    }
)


## Done with dendrogram functionality                                        ##
###############################################################################

###############################################################################
## Do differential gene expression                                           ##
#' Differential expression for comparison columns in the design table
#'
#' @description
#' Older Part B DGE routine: for every `comp_` column of `dfDesign`, fits a
#' separate DESeq2 Wald test and collects log fold changes, adjusted p-values
#' and -log10 p-values in `DEseq2contrastTable`. Superseded by
#' [DGEanalysis()], which reads the model definitions from `dfModel`.
#'
#' @param obj A `bioLOGIC` object with `RSEMcountMatrix`, `dfDesign` and
#'   `parameterList` entries `batchMode`, `parallelProcessing`,
#'   `DEseq2betaPrior` and `primaryAlignmentGeneID`.
#' @param DGEdesignCols Character vector of `dfDesign` comparison columns. The
#'   default is a placeholder string containing R code
#'   (`'names(Obio@dfDesign)[grep("comp_", names(Obio@dfDesign)) ]'`); it is
#'   not evaluated and must be replaced by the evaluated vector.
#' @param createNewResultTable Logical, default `TRUE`: empty
#'   `DEseq2contrastTable` first; `FALSE` merges new contrasts into the
#'   existing table.
#' @param normaliseAllSamplesTogether Logical, default `FALSE`. If `TRUE` all
#'   samples are kept in each fit (samples outside the comparison form level
#'   `"rest"`); if `FALSE` only the samples of the comparison are used.
#' @return The modified `bioLOGIC` object. `DEseq2contrastTable` is a
#'   data.frame with the gene ID column and, for contrast `i` named
#'   `<A>_vs_<B>`: `contrast_i_lg2BaseMean` (log2 baseMean),
#'   `contrast_i_lg2BaseMean_<A>_vs_<B>` (untransformed baseMean, see Note),
#'   `contrast_i_logFC_<A>_vs_<B>`, `contrast_i_stat_<A>_vs_<B>`,
#'   `contrast_i_padj_<A>_vs_<B>` and `contrast_i_lg10p_<A>_vs_<B>`.
#' @details
#' * Comparison columns contain group labels prefixed `1_` (numerator) and
#'   `2_` (denominator) and `""` for samples not in the comparison. The
#'   prefixes are removed and the contrast is `c("condition", A, B)`.
#' * Design `~ condition`, or `~ replicate + condition` in batch mode.
#' * Genes with `NA` padj are removed; padj of 0 is replaced by the smallest
#'   non-zero padj before `-log10()`.
#' * Contrasts are combined with an outer merge on the gene ID; missing
#'   values (including padj) are set to 0.
#' @section Side effects:
#'   Attaches ggpubr and ggplot2 with `library()` for every contrast. DESeq2
#'   messages are printed.
#' @note Because the DESeq2 columns are suffixed before `res$baseMean` is
#'   log2-transformed, `$` partially matches the suffixed column and the
#'   assignment creates a new column; the column labelled
#'   `lg2BaseMean_<A>_vs_<B>` therefore holds untransformed values. Genes
#'   absent from one contrast get padj 0 in the merged table.
#' @examples
#' \dontrun{
#' Obio <- doDGEanalysis(
#'     Obio,
#'     DGEdesignCols = names(Obio@dfDesign)[grep("comp_", names(Obio@dfDesign))]
#' )
#' }
#' @seealso [DGEanalysis()], [doLRTanalysis()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "doDGEanalysis",
    def = function(obj,
                   DGEdesignCols = 'names(Obio@dfDesign)[grep("comp_", names(Obio@dfDesign)) ]',
                   createNewResultTable = TRUE,
                   normaliseAllSamplesTogether = FALSE) {
        #######################################################################
        ## Ensure result table slot is reset                                 ##
        if (createNewResultTable) {
            obj@DEseq2contrastTable <- data.frame(NULL)
        }
        ## Done emptying past results                                        ##
        #######################################################################

        #######################################################################
        ## DGE Analysis                                                      ##
        if (length(DGEdesignCols) > 0) {
            for (i in 1:length(DGEdesignCols)) {
                ## batchMode adds replicate as a blocking factor to the design
                if (obj@parameterList$batchMode) {
                    selCols <- c("sample.id", "sample.group", "replicate", DGEdesignCols[i])
                    designFormula <- as.formula("~ replicate + condition")
                } else {
                    selCols <- c("sample.id", "sample.group", DGEdesignCols[i])
                    designFormula <- as.formula("~ condition")
                }

                colData <- unique(obj@dfDesign[, selCols])
                rownames(colData) <- as.vector(colData$sample.id)
                ## First column (sample.id) is renamed 'condition' and filled with the comparison labels
                colnames(colData)[1] <- "condition"
                colData[, 1] <- colData[, DGEdesignCols[i]]


                if (obj@parameterList$batchMode) {
                    colData$replicate <- as.factor(colData$replicate)
                }


                ## Either drop samples outside the comparison or keep them as level 'rest' for normalisation
                if (!normaliseAllSamplesTogether) {
                    colData <- droplevels(data.frame(colData[colData$condition != "", ]))
                    colData <- colData[order(colData$condition), ]
                } else {
                    colData[colData$condition == "", "condition"] <- "rest"
                }


                colData[, "condition"] <- as.factor(colData[, "condition"])
                colData$sample.group <- as.factor(colData$sample.group)
                # colData$sample.group <- as.factor(colData$sample.group)

                # Remove superflous rows from colData
                ## Extract order for col names ##
                ## Sorted labels: the '1_' group is the numerator, the '2_' group the denominator
                contrasts <- sort(unique(obj@dfDesign[, DGEdesignCols[i]]), decreasing = FALSE)
                contrasts <- contrasts[contrasts != ""]

                ## Remove order suffix
                colData$condition <- gsub("^1_", "", colData$condition)
                colData$condition <- gsub("^2_", "", colData$condition)
                contrasts <- gsub("^1_", "", contrasts)
                contrasts <- gsub("^2_", "", contrasts)

                # Create contrast vector
                # contrast.vector = c([condition],[1_diff.gene set, e.g. mt],[2_baseline, e.g. wt])
                # if (contrasts[2] != "scr"){
                #  contrasts = rev(contrasts)
                # }
                sel.col <- contrasts

                contrast.vector <- append("condition", contrasts)
                colName <- paste(contrasts, collapse = "_vs_")

                if (normaliseAllSamplesTogether) {
                    raw.counts.temp <- obj@RSEMcountMatrix
                } else {
                    raw.counts.temp <- obj@RSEMcountMatrix[, rownames(colData)]
                }


                ## Make factor ##
                colData$condition <- as.factor(colData$condition)
                # colData$sample.group <- as.factor(colData$sample.group)


                dds <- DESeqDataSetFromMatrix(
                    countData = raw.counts.temp[, row.names(colData)],
                    colData   = colData,
                    design    = designFormula
                )

                # dds$condition <- factor(dds$condition, levels=contrasts)
                dds <- DESeq(
                    dds,
                    test = "Wald",
                    parallel = obj@parameterList$parallelProcessing,
                    betaPrior = obj@parameterList$DEseq2betaPrior
                )

                res <- results(dds, contrast = contrast.vector)
                # https://support.bioconductor.org/p/83773/
                # res <- results(dds, contrast=list("conditioncell_type_A","conditioncell_type_B"))


                # Create MA plot
                library(ggpubr)
                library(ggplot2)
                plotname <- paste0("MAplot_", colName)

                # tryCatch({
                #     obj@plotCollection[[plotname]] <- ggmaplot(
                #         res, main = plotname,
                #         fdr = 0.05, fc = 4, size = 1,
                #         palette = c("#B31B21", "#1465AC", "darkgray"),
                #         genenames = as.vector(row.names(res)),
                #         legend = "top", top = 5,
                #         font.label = c("bold", 5),
                #         font.legend = "bold",
                #         font.main = "bold",
                #         ggtheme = ggplot2::theme_minimal())+
                #         theme(plot.title = element_text(hjust = 0.5),
                #               panel.border = element_rect(colour = "black", fill=NA, size=1)
                #         ) + ylim(-10, 10)
                #
                #
                #     #    obj@plotCollection[[plotname]] = print(plotMA(res, main=colName))
                # },
                # error = function(c) "MA plot not produced due to X11 error",
                # warning = function(c) "warning",
                # message = function(c) "message"
                # )

                # Identify most variable genes in the dataset
                # Use sd(row)/mean(row)

                # Create PCA plot based on the most variable genes in the dataset


                #######################################################################

                # Continue with the differential gene expression analysis
                ## reference https://support.bioconductor.org/p/95695/
                # if (obj@parameterList$DEseq2betaPrior == FALSE) {
                #     res <- lfcShrink(dds, coef="log2FoldChange", type="apeglm")
                # }

                ## Rename DESeq2 columns to contrast_<i>_<stat>_<colName>
                res <- data.frame(res)
                names(res) <- paste(names(res), colName, sep = "_")
                res[[obj@parameterList$primaryAlignmentGeneID]] <- rownames(res)


                names(res) <- gsub("log2FoldChange", "logFC", names(res))
                names(res) <- gsub(
                    "logFC",
                    paste("contrast_", i, "_logFC", sep = ""),
                    names(res)
                )

                names(res) <- gsub(
                    "padj",
                    paste("contrast_", i, "_padj", sep = ""),
                    names(res)
                )

                names(res) <- gsub(
                    "stat",
                    paste("contrast_", i, "_stat", sep = ""),
                    names(res)
                )

                ## NB: the column is now baseMean_<colName>; $ partial-matches it for reading but the assignment adds a new 'baseMean' column, giving a log2 column and an untransformed one
                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste("contrast_", i, "_lg2BaseMean", sep = ""),
                    names(res)
                )

                # Remove all rows without a padj
                ## Drop genes with NA padj (independent filtering/outliers) via a numeric -> character -> numeric round trip
                padj.col <- grep("padj", names(res))[1]
                res[, padj.col][is.na(res[, padj.col])] <- ""
                res <- res[res[, padj.col] != "", ]
                res[, padj.col] <- as.numeric(res[, padj.col])

                ## Add log10p column ##
                padj <- names(res)[grep("_padj_", names(res))]
                lg10p <- gsub("padj", "lg10p", padj)

                for (z in 1:length(padj)) {
                    ## padj == 0 -> smallest non-zero padj so that -log10 stays finite
                    preprocess <- as.numeric(res[, padj[z]])
                    minNum <- min(preprocess[preprocess != 0])
                    preprocess[preprocess == 0] <- minNum

                    # if (length(grep("padj_LRT", padj[i])) > 0){
                    #     preprocess <- as.numeric(res[,padj[z]])
                    #     minNum <- min(preprocess[preprocess != 0])
                    #     preprocess[preprocess == 0] <- minNum
                    # } else {
                    #     preprocess <- as.numeric(res[,padj[z]])
                    # }

                    temp <- -1 * log10(preprocess)
                    # temp[temp >= 50] = 50
                    res[, lg10p[z]] <- temp
                }

                col.vector <- c(
                    obj@parameterList$primaryAlignmentGeneID,
                    names(res)[grep("contrast", names(res))]
                )

                res <- res[, col.vector]

                ## Make all numeric columns numeric ##
                res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)

                ###############################################################
                ## lg10p 0.00 > 0.001                                        ##
                # lg10pCol <- names(res)[grep("lg10p", names(res))]
                # logFCcol <- names(res)[grep("logFC", names(res))]
                #
                # res[,lg10pCol] <- res[,lg10pCol] + 0.001
                # res[res[,logFCcol] == 0, lg10pCol] <- 0

                ## Done                                                      ##
                ###############################################################

                ###############################################################
                ## Make diagnostic Volcano plot                              ##
                ## dfVplot and the plot variables are only used by the commented-out volcano plot
                dfVplot <- res
                dfVplot[["Significance"]] <- "NS"
                dfVplot[dfVplot[, grep("padj", names(dfVplot))] < 0.05 & dfVplot[, grep("logFC", names(dfVplot))] > 2, "Significance"] <- "Up"
                dfVplot[dfVplot[, grep("padj", names(dfVplot))] < 0.05 & dfVplot[, grep("logFC", names(dfVplot))] < -2, "Significance"] <- "Down"
                nrow(dfVplot[dfVplot$Significance == "Up", ])
                nrow(dfVplot[dfVplot$Significance == "Down", ])

                dsize <- 1
                alpha <- I(0.5)
                shape <- 21

                # tryCatch({
                #     library(ggplot2)
                #     plotname <- paste0("Volcano_Plot_", colName)
                #     obj@plotCollection[[plotname]] <- ggplot(
                #         data=dfVplot,
                #         aes_string(
                #             x=names(res)[grep("logFC", names(res))],
                #             y=names(res)[grep("lg10p", names(res))],
                #             fill = "Significance", alpha = alpha
                #         )
                #     ) + geom_vline(xintercept = 0, color = "black", size=0.5
                #     ) + geom_hline(yintercept = 0, color = "black", size=0.5
                #     ) + geom_vline(xintercept = c(-2,2), color = "red", size=0.5,linetype = 2
                #     ) + geom_hline(yintercept = c(1.3), color = "red", size=0.5,linetype = 2
                #     ) + geom_point(shape=shape
                #     ) + labs(title = plotname, y = "-log10(padjust)"
                #     ) +  theme(
                #         axis.text.y   = element_text(size=8),
                #         axis.text.x   = element_text(size=8),
                #         axis.title.y  = element_text(size=8),
                #         axis.title.x  = element_text(size=8),
                #         axis.line = element_line(colour = "black"),
                #         panel.border = element_rect(colour = "black", fill=NA, size=1),
                #         plot.title = element_text(hjust = 0.5, size = 12),
                #         panel.grid.minor = element_blank()
                #     ) + scale_x_continuous(breaks=c(-2,2,seq(-30,30,5))
                #     ) + scale_y_continuous(breaks=c(seq(0,400,5))
                #     ) + scale_color_manual(values=c("black", "black", "black")
                #     ) + scale_fill_manual(values=c("blue", "grey", "red")
                #     ) + guides(color = FALSE
                #     )
                #
                #
                #     #obj@plotCollection[[plotname]] = print(plotMA(res, main=colName))
                # },
                # error = function(c) "MA plot not produced due to X11 error",
                # warning = function(c) "warning",
                # message = function(c) "message"
                #
                # )
                ## Done diagnostic Volcano plot                              ##
                ###############################################################

                ## Add to result array ##
                ## Accumulate contrasts; after the outer merge missing values (also padj) become 0
                if (nrow(obj@DEseq2contrastTable) == 0) {
                    obj@DEseq2contrastTable <- res
                } else {
                    obj@DEseq2contrastTable <- merge(
                        obj@DEseq2contrastTable,
                        res,
                        by.x = obj@parameterList$primaryAlignmentGeneID,
                        by.y = obj@parameterList$primaryAlignmentGeneID,
                        all = TRUE
                    )
                    obj@DEseq2contrastTable[is.na(obj@DEseq2contrastTable)] <- 0
                }
            }
            ####################################
            ## End for loop for DGE         ####
            ####################################
        } ## Ed DGE


        return(obj)
    }
)

## Done LRT/DGE method                                                       ##
###############################################################################


###############################################################################
## Do LRT analysis                                                           ##
#' Likelihood ratio tests for LRT columns in the design table
#'
#' @description
#' Older Part B LRT routine: for every `LRT_` column of `dfDesign`, fits a
#' DESeq2 likelihood ratio test (full `~ condition` versus reduced `~ 1`, or
#' with `replicate` in batch mode) and collects the results in
#' `DEseq2LRTtable`. Superseded by [LRTanalysis()].
#'
#' @param obj A `bioLOGIC` object with `RSEMcountMatrix`, `dfDesign` and
#'   `parameterList` entries `batchMode`, `parallelProcessing` and
#'   `primaryAlignmentGeneID`.
#' @param LRTdesignCols Character vector of `dfDesign` LRT columns. The default
#'   is a placeholder string containing R code
#'   (`'names(Obio@dfDesign)[grep("LRT_", names(Obio@dfDesign)) ]'`); it is
#'   not evaluated and must be replaced by the evaluated vector.
#' @param createNewResultTable Logical, default `TRUE`: empty
#'   `DEseq2LRTtable` first; `FALSE` merges into the existing table.
#' @return The modified `bioLOGIC` object. `DEseq2LRTtable` is a data.frame
#'   with the gene ID column and, per LRT column `<col>`:
#'   `contrast_L_lg2BaseMean_<col>` (log2 baseMean), `contrast_L_padj_<col>`
#'   and `contrast_L_lg10p_<col>`.
#' @details
#' * Samples with `""` in the LRT column are dropped; `1_`/`2_` prefixes are
#'   removed from the group labels.
#' * log2FoldChange, lfcSE, pvalue and stat are not kept.
#' * Genes with `NA` padj are removed; padj of 0 is replaced by the smallest
#'   non-zero padj before `-log10()`.
#' * Tables for several columns are combined with an outer merge; missing
#'   values are set to 0.
#' @section Side effects:
#'   DESeq2 messages are printed.
#' @examples
#' \dontrun{
#' Obio <- doLRTanalysis(
#'     Obio,
#'     LRTdesignCols = names(Obio@dfDesign)[grep("LRT_", names(Obio@dfDesign))]
#' )
#' }
#' @seealso [LRTanalysis()], [doDGEanalysis()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "doLRTanalysis",
    def = function(obj,
                   LRTdesignCols = 'names(Obio@dfDesign)[grep("LRT_", names(Obio@dfDesign)) ]',
                   createNewResultTable = TRUE) {
        #######################################################################
        ## Ensure result table slot is reset                                 ##
        if (createNewResultTable) {
            obj@DEseq2LRTtable <- data.frame(NULL)
        }
        ## Done emptying past results                                        ##
        #######################################################################


        if (length(LRTdesignCols) > 0) {
            for (i in 1:length(LRTdesignCols)) {
                if (obj@parameterList$batchMode) {
                    selCols <- c("sample.id", "sample.group", "replicate", LRTdesignCols[i])
                    designFormula <- as.formula("~ replicate + condition")
                } else {
                    selCols <- c("sample.id", "sample.group", LRTdesignCols[i])
                    designFormula <- as.formula("~ condition")
                }

                colData <- unique(obj@dfDesign[, selCols])
                rownames(colData) <- as.vector(colData$sample.id)
                colnames(colData)[1] <- "condition"
                ## First column (sample.id) is renamed 'condition' and filled with the LRT labels
                colData[, 1] <- as.factor(colData[, LRTdesignCols[i]])
                colData$sample.group <- as.factor(colData$sample.group)

                # Remove superflous rows from colData
                colData <- droplevels(data.frame(colData[colData$condition != "", ]))


                colData <- colData[order(colData$condition), ]

                ## Extract order for col names ##
                contrasts <- sort(unique(obj@dfDesign[, LRTdesignCols[i]]), decreasing = FALSE)
                contrasts <- contrasts[contrasts != ""]

                ## Remove order suffix
                colData$condition <- gsub("^1_", "", colData$condition)
                colData$condition <- gsub("^2_", "", colData$condition)
                contrasts <- gsub("^1_", "", contrasts)
                contrasts <- gsub("^2_", "", contrasts)

                # Create contrast vector
                # contrast.vector = c([condition],[1_diff.gene set, e.g. mt],[2_baseline, e.g. wt])
                # if (contrasts[2] != "scr"){
                #  contrasts = rev(contrasts)
                # }
                sel.col <- contrasts

                contrast.vector <- append("condition", contrasts)
                colName <- paste(contrasts, collapse = "_vs_")

                raw.counts.temp <- obj@RSEMcountMatrix[, rownames(colData)]

                ## Make factor ##
                colData$condition <- as.factor(colData$condition)
                colData$sample.group <- as.factor(colData$sample.group)

                if (obj@parameterList$batchMode) {
                    colData$replicate <- as.factor(colData$replicate)
                }

                dds <- DESeqDataSetFromMatrix(
                    countData = raw.counts.temp[, row.names(colData)],
                    colData   = colData,
                    design    = designFormula
                )


                ## Perform LRT ##
                ## Reduced model drops 'condition' (keeps replicate in batch mode)
                if (obj@parameterList$batchMode) {
                    reducedFormula <- as.formula("~ replicate")
                } else {
                    reducedFormula <- as.formula("~ 1")
                }

                dds <- DESeq(
                    dds,
                    test = "LRT",
                    parallel = obj@parameterList$parallelProcessing,
                    reduced = reducedFormula
                )

                res <- results(dds)

                ###############################################################
                ## Add result to result collection                           ##

                # Continue with the differential gene expression analysis
                res <- data.frame(res)
                res[[obj@parameterList$primaryAlignmentGeneID]] <- rownames(res)

                ## Only baseMean (log2) and padj are kept; log2FoldChange, lfcSE, pvalue and stat are dropped
                res$stat <- NULL

                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste0("contrast_L_lg2BaseMean_", LRTdesignCols[i]),
                    names(res)
                )

                names(res) <- gsub(
                    "padj",
                    paste0("contrast_L_padj_", LRTdesignCols[i]),
                    names(res)
                )


                # Remove all rows without a padj
                ## Drop genes with NA padj via a numeric -> character -> numeric round trip
                padj.col <- grep("padj", names(res))[1]
                res[, padj.col][is.na(res[, padj.col])] <- ""
                res <- res[res[, padj.col] != "", ]
                res[, padj.col] <- as.numeric(res[, padj.col])

                ## Add log10p column ##
                padj <- names(res)[grep("_padj_", names(res))]
                lg10p <- gsub("padj", "lg10p", padj)

                for (z in 1:length(padj)) {
                    preprocess <- as.numeric(res[, padj[z]])
                    minNum <- min(preprocess[preprocess != 0])
                    preprocess[preprocess == 0] <- minNum

                    # if (length(grep("padj_LRT", padj[i])) > 0){
                    #     preprocess <- as.numeric(res[,padj[z]])
                    #     minNum <- min(preprocess[preprocess != 0])
                    #     preprocess[preprocess == 0] <- minNum
                    # } else {
                    #     preprocess <- as.numeric(res[,padj[z]])
                    # }

                    temp <- -1 * log10(preprocess)
                    # temp[temp >= 50] = 50
                    res[, lg10p[z]] <- temp
                }

                col.vector <- c(
                    obj@parameterList$primaryAlignmentGeneID,
                    names(res)[grep("contrast", names(res))]
                )

                res <- res[, col.vector]

                ## Make all numeric columns numierc ##
                ## Make all numeric columns numierc ##
                res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)

                ###############################################################
                ## lg10p 0.00 > 0.001                                        ##
                # lg10pCol <- names(res)[grep("lg10p", names(res))]
                # logFCcol <- names(res)[grep("logFC", names(res))]
                #
                # res[,lg10pCol] <- res[,lg10pCol] + 0.001
                # res[res[,logFCcol] == 0, lg10pCol] <- 0

                ## Done                                                      ##
                ###############################################################

                ## Add to result array ##
                ## Accumulate LRT results; after the outer merge missing values become 0
                if (nrow(obj@DEseq2LRTtable) == 0) {
                    obj@DEseq2LRTtable <- res
                } else {
                    obj@DEseq2LRTtable <- merge(
                        obj@DEseq2LRTtable,
                        res,
                        by.x = obj@parameterList$primaryAlignmentGeneID,
                        by.y = obj@parameterList$primaryAlignmentGeneID,
                        all = TRUE
                    )
                    obj@DEseq2LRTtable[is.na(obj@DEseq2LRTtable)] <- 0
                }


                ## Done adding to result collection                          ##
                ###############################################################
            }


            ####################################
            ## End for loop for LRT         ####
            ####################################
        }


        ## Done with LRT Analysis                                            ##
        #######################################################################

        return(obj)
    }
)

## Done LRT method                                                       ##
###############################################################################

###############################################################################
## Do differential gene expression                                           ##

# debug <- as.vector(NULL, mode = "character")
#' Differential expression for the Wald models in dfModel
#'
#' @description
#' Main Part B DGE routine: for every row of `dfModel` with `test == "Wald"`,
#' builds a DESeq2 data set with the model formula of that row, runs
#' [DESeq2::DESeq()] and appends the results (log2 base mean, log fold change,
#' Wald statistic, padj, -log10 padj) to `DEseq2contrastTable`.
#'
#' @param obj A `bioLOGIC` object with `RSEMcountMatrix`, `dfDesign`,
#'   `dfModel` and `parameterList` entries `parallelProcessing`,
#'   `primaryAlignmentGeneID` and (when saving) `reportTableDir`.
#' @param createNewResultTable Logical, default `TRUE`: empty
#'   `DEseq2contrastTable` and remove `MAplot*`/`Volcano*` entries from
#'   `plotCollection` first; `FALSE` merges new results into the existing
#'   table.
#' @param saveDEseq2outputForEachComparison Logical, default `FALSE`. If
#'   `TRUE` the unmodified DESeq2 result of each comparison is written to
#'   `parameterList$reportTableDir`.
#' @return The modified `bioLOGIC` object. `DEseq2contrastTable` is a
#'   data.frame with the gene ID column and, for model row `i` with contrast
#'   name `<A>_vs_<B>`: `contrast_i_lg2BaseMean` (log2 baseMean),
#'   `contrast_i_lg2BaseMean_<A>_vs_<B>` (untransformed baseMean, see Note),
#'   `contrast_i_logFC_<A>_vs_<B>`, `contrast_i_stat_<A>_vs_<B>`,
#'   `contrast_i_padj_<A>_vs_<B>` and `contrast_i_lg10p_<A>_vs_<B>`.
#'   `plotCollection` may lose MA/volcano plots (see `createNewResultTable`).
#' @details
#' Required `dfModel` columns: `test`, `model` (formula string, e.g.
#' `"~ condition"`), `comparisonID` (name of the `dfDesign` column holding the
#' groups), `normalizeAllSamplesTogether` and `betaPrior` (`"TRUE"`/`"FALSE"`).
#' * Additional design variables are taken from the model formula (terms split
#'   at `+` and `:`); non-numeric ones are converted to factors.
#' * The `comparisonID` column is renamed `condition`. Samples with `""` are
#'   dropped, or kept as level `"rest"` if `normalizeAllSamplesTogether` is
#'   `TRUE`. Group prefixes `1_` (numerator) and `2_` (denominator) are
#'   removed.
#' * With `betaPrior = TRUE` results are extracted with
#'   `contrast = c("condition", A, B)`; otherwise `results(dds)` returns the
#'   last coefficient of the design.
#' * Genes with `NA` padj are removed; padj of 0 is replaced by the smallest
#'   non-zero padj before `-log10()`. Models are combined with an outer merge
#'   on the gene ID and missing values set to 0.
#' @section Side effects:
#'   The per-comparison DESeq2 fits run in parallel forked processes when
#'   several cores are available (`options(biologicSeqTools2.cores)` or a Slurm
#'   allocation, see [biologicSeqTools2-package]); results are identical.
#'   Writes `<reportTableDir><A>_vs_<B>.txt` (tab-separated, with row names)
#'   per comparison if `saveDEseq2outputForEachComparison = TRUE`. DESeq2
#'   messages are printed.
#' @note Without beta prior the reported log fold change is the last design
#'   coefficient (last factor level versus reference level), which is not
#'   guaranteed to correspond to `<A>_vs_<B>`. The column labelled
#'   `lg2BaseMean_<A>_vs_<B>` holds untransformed baseMean (partial matching of
#'   `res$baseMean`). Genes absent from one model get padj 0 in the merged
#'   table.
#' @examples
#' \dontrun{
#' Obio <- DGEanalysis(
#'     obj = Obio,
#'     createNewResultTable = TRUE,
#'     saveDEseq2outputForEachComparison = FALSE
#' )
#' head(Obio@DEseq2contrastTable)
#' }
#' @seealso [LRTanalysis()], [doDGEanalysis()], [loadDESeq2outputFromFile()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "DGEanalysis",
    def = function(obj,
                   createNewResultTable = TRUE,
                   saveDEseq2outputForEachComparison = FALSE) {
        #######################################################################
        ##  Start with DGE analysis                                          ##
        # obj@dfModel$comparison <- levels(droplevels(obj@dfModel$comparison))
        dfDGE <- obj@dfModel

        ## Only Wald rows of dfModel are handled here; LRT rows go to LRTanalysis()
        dfDGE <- dfDGE[dfDGE$test == "Wald", ]


        #######################################################################
        ## Ensure result table slot is reset                                 ##
        if (createNewResultTable) {
            ## Remove previously stored MA/volcano plots
            pos <- c(
                grep("MAplot", names(obj@plotCollection)),
                grep("Volcano", names(obj@plotCollection))
            )
            if (length(pos) > 0) {
                obj@plotCollection <- obj@plotCollection[-pos]
            }

            obj@DEseq2contrastTable <- data.frame(NULL)
        }
        ## Done emptying past results                                        ##
        #######################################################################


        ###########################################################################
        ## Begin DEseq2 block                                                    ##
        if (nrow(dfDGE) > 0) {
            ## Each comparison is an independent DESeq2 fit: the fits run in parallel when
            ## several cores are available (see .bstCores) and are merged below in the original order.
            resList <- .bstLapply(seq_len(nrow(dfDGE)), function(i) {
                designFormula <- as.formula(as.vector(dfDGE[i, "model"]))
                ## Extra design variables from the model formula (split at '+' and ':')
                addCols <- as.vector(dfDGE[i, "model"])
                addCols <- gsub("~", "", addCols)
                addCols <- unlist(strsplit(addCols, "[+]"))
                addCols <- gsub(" ", "", addCols)
                addCols <- sapply(addCols, function(x) unlist(strsplit(x, ":")))
                addCols <- unique(Reduce(c, addCols))

                addCols <- addCols[addCols != "condition"]

                selCols <- c("sample.id", as.vector(dfDGE[i, "comparisonID"]), addCols, "sample.group")

                colData <- unique(obj@dfDesign[, selCols])
                ## The comparisonID column becomes 'condition'
                names(colData) <- gsub(as.vector(paste0("^", dfDGE[i, "comparisonID"], "$")), "condition", names(colData))
                rownames(colData) <- as.vector(colData$sample.id)
                colData$sample.id <- NULL


                if (!as.logical(dfDGE[i, "normalizeAllSamplesTogether"])) {
                    colData <- droplevels(data.frame(colData[colData$condition != "", ]))
                    colData <- colData[order(colData$condition), ]
                } else {
                    colData[colData$condition == "", "condition"] <- "rest"
                }


                contrasts <- sort(as.vector(unique(colData[, "condition"])), decreasing = FALSE)
                contrasts <- contrasts[contrasts != "rest"]
                contrasts <- contrasts[contrasts != ""]

                colData$condition <- gsub("^1_", "", colData$condition)
                colData$condition <- gsub("^2_", "", colData$condition)


                fCols <- c("condition", addCols)
                ## Non-numeric design variables become factors
                for (j in 1:length(fCols)) {
                    if (!is.numeric(colData[, fCols[j]])) {
                        colData[, fCols[j]] <- as.factor(colData[, fCols[j]])
                    }
                }

                colData[, "condition"] <- as.factor(colData[, "condition"])
                colData$sample.group <- as.factor(colData$sample.group)


                contrasts <- gsub("^1_", "", contrasts)
                contrasts <- gsub("^2_", "", contrasts)

                # Create contrast vector
                # contrast.vector = c([condition],[1_diff.gene set, e.g. mt],[2_baseline, e.g. wt])
                # if (contrasts[2] != "scr"){
                #  contrasts = rev(contrasts)
                # }
                sel.col <- contrasts

                contrast.vector <- append("condition", contrasts)
                colName <- paste(contrasts, collapse = "_vs_")
                # colName

                if (as.logical(dfDGE[i, "normalizeAllSamplesTogether"])) {
                    raw.counts.temp <- obj@RSEMcountMatrix
                } else {
                    raw.counts.temp <- obj@RSEMcountMatrix[, rownames(colData)]
                }

                colData$condition <- as.factor(colData$condition)


                dds <- DESeq2::DESeqDataSetFromMatrix(
                    countData = raw.counts.temp[, row.names(colData)],
                    colData   = colData,
                    design    = designFormula
                )

                # dds$condition <- factor(dds$condition, levels=contrasts)
                if (as.vector(dfDGE[i, "betaPrior"]) == "TRUE") {
                    betaPrior <- TRUE
                } else {
                    betaPrior <- FALSE
                }

                dds <- DESeq2::DESeq(
                    dds,
                    test = as.vector(dfDGE[i, "test"]),
                    parallel = obj@parameterList$parallelProcessing,
                    betaPrior = betaPrior
                )

                ## NB: without betaPrior, results(dds) returns the last design coefficient (last level vs reference), not contrast.vector
                if (betaPrior) {
                    res <- DESeq2::results(dds, contrast = contrast.vector)
                } else {
                    res <- DESeq2::results(dds)
                }


                ## Save to file if
                if (saveDEseq2outputForEachComparison) {
                    FN <- paste0(
                        obj@parameterList$reportTableDir,
                        colName,
                        ".txt"
                    )

                    write.table(
                        res,
                        FN,
                        sep = "\t"
                    )
                }

                # https://support.bioconductor.org/p/83773/
                # res <- results(dds, contrast=list("conditioncell_type_A","conditioncell_type_B"))

                ##################################
                ##################################
                ## Inactivate plot routine here ##
                ## 20210523                     ##
                ##################################
                ##################################

                # Create MA plot
                # library(ggpubr)
                # library(ggplot2)
                # plotname <- paste0("MAplot_", colName)
                #
                # ## Debug
                # # debug <- c(
                # #     debug,
                # #     plotname
                # # )
                # ##
                #
                # tryCatch({
                #     obj@plotCollection[[plotname]] <- ggmaplot(
                #         res, main = plotname,
                #         fdr = 0.05, fc = 4, size = 1,
                #         palette = c("#B31B21", "#1465AC", "darkgray"),
                #         genenames = as.vector(row.names(res)),
                #         legend = "top", top = 5,
                #         font.label = c("bold", 5),
                #         font.legend = "bold",
                #         font.main = "bold",
                #         ggtheme = ggplot2::theme_minimal())+
                #         theme(plot.title = element_text(hjust = 0.5),
                #               panel.border = element_rect(colour = "black", fill=NA, size=1)
                #         ) + ylim(-10, 10)
                #
                #
                #     #    obj@plotCollection[[plotname]] = print(plotMA(res, main=colName))
                # },
                # error = function(c) "MA plot not produced due to X11 error",
                # warning = function(c) "warning",
                # message = function(c) "message"
                # )

                ######################################
                ######################################
                ## Inactivate plot routine here end ##
                ## 20210523                         ##
                ######################################
                ######################################
                # Identify most variable genes in the dataset
                # Use sd(row)/mean(row)

                # Create PCA plot based on the most variable genes in the dataset


                #######################################################################

                # Continue with the differential gene expression analysis
                ## reference https://support.bioconductor.org/p/95695/
                # if (obj@parameterList$DEseq2betaPrior == FALSE) {
                #     res <- lfcShrink(dds, coef="log2FoldChange", type="apeglm")
                # }

                res <- data.frame(res)
                names(res) <- paste(names(res), colName, sep = "_")
                res[[obj@parameterList$primaryAlignmentGeneID]] <- rownames(res)


                names(res) <- gsub("log2FoldChange", "logFC", names(res))
                names(res) <- gsub(
                    "logFC",
                    paste("contrast_", i, "_logFC", sep = ""),
                    names(res)
                )

                names(res) <- gsub(
                    "padj",
                    paste("contrast_", i, "_padj", sep = ""),
                    names(res)
                )

                names(res) <- gsub(
                    "stat",
                    paste("contrast_", i, "_stat", sep = ""),
                    names(res)
                )

                ## NB: $ partial-matches baseMean_<colName>; the assignment adds a separate log2 'baseMean' column
                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste("contrast_", i, "_lg2BaseMean", sep = ""),
                    names(res)
                )

                # Remove all rows without a padj
                ## Drop genes with NA padj via a numeric -> character -> numeric round trip
                padj.col <- grep("padj", names(res))[1]
                res[, padj.col][is.na(res[, padj.col])] <- ""
                res <- res[res[, padj.col] != "", ]
                res[, padj.col] <- as.numeric(res[, padj.col])

                ## Add log10p column ##
                padj <- names(res)[grep("_padj_", names(res))]
                lg10p <- gsub("padj", "lg10p", padj)

                for (z in 1:length(padj)) {
                    preprocess <- as.numeric(res[, padj[z]])
                    minNum <- min(preprocess[preprocess != 0])
                    preprocess[preprocess == 0] <- minNum

                    # if (length(grep("padj_LRT", padj[i])) > 0){
                    #     preprocess <- as.numeric(res[,padj[z]])
                    #     minNum <- min(preprocess[preprocess != 0])
                    #     preprocess[preprocess == 0] <- minNum
                    # } else {
                    #     preprocess <- as.numeric(res[,padj[z]])
                    # }

                    temp <- -1 * log10(preprocess)
                    # temp[temp >= 50] = 50
                    res[, lg10p[z]] <- temp
                }

                col.vector <- c(
                    obj@parameterList$primaryAlignmentGeneID,
                    names(res)[grep("contrast", names(res))]
                )

                res <- res[, col.vector]

                ## Make all numeric columns numeric ##
                res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)

                ###############################################################
                ## lg10p 0.00 > 0.001                                        ##
                # lg10pCol <- names(res)[grep("lg10p", names(res))]
                # logFCcol <- names(res)[grep("logFC", names(res))]
                #
                # res[,lg10pCol] <- res[,lg10pCol] + 0.001
                # res[res[,logFCcol] == 0, lg10pCol] <- 0

                ## Done                                                      ##
                ###############################################################

                ###############################################################
                ## Make diagnostic Volcano plot                              ##
                # dfVplot <- res
                # dfVplot[["Significance"]] <- "NS"
                # dfVplot[dfVplot[,grep("padj", names(dfVplot))] < 0.05 & dfVplot[,grep("logFC", names(dfVplot))] > 2, "Significance"] <- "Up"
                # dfVplot[dfVplot[,grep("padj", names(dfVplot))] < 0.05 & dfVplot[,grep("logFC", names(dfVplot))] < -2, "Significance"] <- "Down"
                # nrow(dfVplot[dfVplot$Significance == "Up",])
                # nrow(dfVplot[dfVplot$Significance == "Down",])
                #
                # dsize <- 1
                # alpha <- I(0.5)
                # shape <- 21
                #
                # tryCatch({
                #     library(ggplot2)
                #     plotname <- paste0("Volcano_Plot_", colName)
                #     obj@plotCollection[[plotname]] <- ggplot(
                #         data=dfVplot,
                #         aes_string(
                #             x=names(res)[grep("logFC", names(res))],
                #             y=names(res)[grep("lg10p", names(res))],
                #             fill = "Significance", alpha = alpha
                #         )
                #     ) + geom_vline(xintercept = 0, color = "black", size=0.5
                #     ) + geom_hline(yintercept = 0, color = "black", size=0.5
                #     ) + geom_vline(xintercept = c(-2,2), color = "red", size=0.5,linetype = 2
                #     ) + geom_hline(yintercept = c(1.3), color = "red", size=0.5,linetype = 2
                #     ) + geom_point(shape=shape
                #     ) + labs(title = plotname, y = "-log10(padjust)"
                #     ) +  theme(
                #         axis.text.y   = element_text(size=8),
                #         axis.text.x   = element_text(size=8),
                #         axis.title.y  = element_text(size=8),
                #         axis.title.x  = element_text(size=8),
                #         axis.line = element_line(colour = "black"),
                #         panel.border = element_rect(colour = "black", fill=NA, size=1),
                #         plot.title = element_text(hjust = 0.5, size = 12),
                #         panel.grid.minor = element_blank()
                #     ) + scale_x_continuous(breaks=c(-2,2,seq(-30,30,5))
                #     ) + scale_y_continuous(breaks=c(seq(0,400,5))
                #     ) + scale_color_manual(values=c("black", "black", "black")
                #     ) + scale_fill_manual(values=c("blue", "grey", "red")
                #     ) + guides(color = FALSE
                #     )
                #
                #
                #     #obj@plotCollection[[plotname]] = print(plotMA(res, main=colName))
                # },
                # error = function(c) "MA plot not produced due to X11 error",
                # warning = function(c) "warning",
                # message = function(c) "message"
                #
                # )
                ## Done diagnostic Volcano plot                              ##
                ###############################################################


                res
            }, parallel = !isTRUE(obj@parameterList$parallelProcessing))

            ## Add to result array ##
            ## Accumulate models; after the outer merge missing values (also padj) become 0
            for (i in 1:nrow(dfDGE)) {
                res <- resList[[i]]
                if (nrow(obj@DEseq2contrastTable) == 0) {
                    obj@DEseq2contrastTable <- res
                } else {
                    obj@DEseq2contrastTable <- merge(
                        obj@DEseq2contrastTable,
                        res,
                        by.x = obj@parameterList$primaryAlignmentGeneID,
                        by.y = obj@parameterList$primaryAlignmentGeneID,
                        all = TRUE
                    )
                    obj@DEseq2contrastTable[is.na(obj@DEseq2contrastTable)] <- 0
                }
            }
        }

        ## End DEseq2 analysis                                               ##
        #######################################################################

        return(obj)
    }
)

## Done LRT/DGE method                                                       ##
###############################################################################

###############################################################################
## Do LRT analysis                                                           ##
#' Likelihood ratio tests for the LRT models in dfModel
#'
#' @description
#' Main Part B LRT routine: for every row of `dfModel` with `test == "LRT"`,
#' fits the full and reduced models given in that row with [DESeq2::DESeq()]
#' and appends log2 base mean, padj and -log10 padj to `DEseq2LRTtable`.
#'
#' @param obj A `bioLOGIC` object with `RSEMcountMatrix`, `dfDesign`,
#'   `dfModel` and `parameterList` entries `parallelProcessing` and
#'   `primaryAlignmentGeneID`.
#' @param createNewResultTable Logical, default `TRUE`: empty
#'   `DEseq2LRTtable` first; `FALSE` merges into the existing table.
#' @return The modified `bioLOGIC` object. `DEseq2LRTtable` is a data.frame
#'   with the gene ID column and, per model row with `comparison` value
#'   `<name>`: `contrast_L_lg2BaseMean_<name>` (log2 baseMean),
#'   `contrast_L_padj_<name>` and `contrast_L_lg10p_<name>`.
#' @details
#' Required `dfModel` columns: `test`, `model`, `reducedModel` (formula
#' strings), `comparisonID`, `comparison` and `normalizeAllSamplesTogether`.
#' * Additional design variables are taken from the model formula (terms split
#'   at `+` only); the `comparisonID` column becomes `condition`.
#' * Samples with `""` are dropped, or kept as level `"rest"` if
#'   `normalizeAllSamplesTogether` is `TRUE`.
#' * log2FoldChange, lfcSE, pvalue and stat are not kept. Genes with `NA` padj
#'   are removed; padj of 0 is replaced by the smallest non-zero padj before
#'   `-log10()`. Models are combined with an outer merge, missing values set
#'   to 0.
#' @section Side effects:
#'   The per-comparison DESeq2 fits run in parallel forked processes when
#'   several cores are available (`options(biologicSeqTools2.cores)` or a Slurm
#'   allocation, see [biologicSeqTools2-package]); results are identical.
#'   DESeq2 messages are printed.
#' @note Interaction terms (`a:b`) in `model` are not split into their
#'   variables, so column selection from `dfDesign` fails for such models.
#' @examples
#' \dontrun{
#' Obio <- LRTanalysis(obj = Obio, createNewResultTable = TRUE)
#' head(Obio@DEseq2LRTtable)
#' }
#' @seealso [DGEanalysis()], [doLRTanalysis()], [loadDESeq2outputFromFile()]
#' @family DESeq2 analysis functions
#' @export
setGeneric(
    name = "LRTanalysis",
    def = function(obj,
                   createNewResultTable = TRUE) {
        #######################################################################
        ## Ensure result table slot is reset                                 ##
        if (createNewResultTable) {
            obj@DEseq2LRTtable <- data.frame(NULL)
        }
        ## Done emptying past results                                        ##
        #######################################################################

        dfDGE <- obj@dfModel
        ## Only LRT rows of dfModel are handled here
        dfDGE <- dfDGE[dfDGE$test == "LRT", ]

        if (nrow(dfDGE) > 0) {
            ## Each comparison is an independent DESeq2 fit: the fits run in parallel when
            ## several cores are available (see .bstCores) and are merged below in the original order.
            resList <- .bstLapply(seq_len(nrow(dfDGE)), function(i) {
                designFormula <- as.formula(as.vector(dfDGE[i, "model"]))
                addCols <- as.vector(dfDGE[i, "model"])
                ## Split at '+' only: interaction terms (a:b) stay unsplit and fail the column selection below
                addCols <- gsub("~", "", addCols)
                addCols <- unlist(strsplit(addCols, "[+]"))
                addCols <- gsub(" ", "", addCols)
                addCols <- addCols[addCols != "condition"]

                selCols <- unique(c("sample.id", as.vector(dfDGE[i, "comparisonID"]), addCols, "sample.group"))

                colData <- unique(obj@dfDesign[, selCols])
                names(colData) <- gsub(as.vector(paste0("^", dfDGE[i, "comparisonID"], "$")), "condition", names(colData))
                rownames(colData) <- as.vector(colData$sample.id)
                colData$sample.id <- NULL


                if (!as.logical(dfDGE[i, "normalizeAllSamplesTogether"])) {
                    colData <- droplevels(data.frame(colData[colData$condition != "", ]))
                    colData <- colData[order(colData$condition), ]
                } else {
                    colData[colData$condition == "", "condition"] <- "rest"
                }

                colData$condition <- gsub("^1_", "", colData$condition)
                colData$condition <- gsub("^2_", "", colData$condition)


                fCols <- c("condition", addCols)
                fCols <- fCols[fCols %in% colnames(colData)]

                for (j in 1:length(fCols)) {
                    if (!is.numeric(colData[, fCols[j]])) {
                        colData[, fCols[j]] <- as.factor(colData[, fCols[j]])
                    }
                }

                colData[, "condition"] <- as.factor(colData[, "condition"])
                colData$sample.group <- as.factor(colData$sample.group)


                contrasts <- sort(as.vector(unique(colData[, "condition"])), decreasing = FALSE)
                contrasts <- contrasts[contrasts != "rest"]
                contrasts <- contrasts[contrasts != ""]

                contrasts <- gsub("^1_", "", contrasts)
                contrasts <- gsub("^2_", "", contrasts)

                # Create contrast vector
                # contrast.vector = c([condition],[1_diff.gene set, e.g. mt],[2_baseline, e.g. wt])
                # if (contrasts[2] != "scr"){
                #  contrasts = rev(contrasts)
                # }
                sel.col <- contrasts

                contrast.vector <- append("condition", contrasts)
                colName <- paste(contrasts, collapse = "_vs_")

                if (as.logical(dfDGE[i, "normalizeAllSamplesTogether"])) {
                    raw.counts.temp <- obj@RSEMcountMatrix
                } else {
                    raw.counts.temp <- obj@RSEMcountMatrix[, rownames(colData)]
                }

                colData$condition <- as.factor(colData$condition)

                dds <- DESeqDataSetFromMatrix(
                    countData = raw.counts.temp[, row.names(colData)],
                    colData   = colData,
                    design    = designFormula
                )

                ## Reduced model is taken from dfModel$reducedModel
                dds <- DESeq(
                    dds,
                    test = as.vector(dfDGE[i, "test"]),
                    parallel = obj@parameterList$parallelProcessing,
                    reduced = as.formula(as.vector(dfDGE[i, "reducedModel"]))
                )

                res <- results(dds)

                ###############################################################
                ## Add result to result collection                           ##

                # Continue with the differential gene expression analysis
                res <- data.frame(res)
                res[[obj@parameterList$primaryAlignmentGeneID]] <- rownames(res)

                ## Only baseMean (log2) and padj are kept
                res$stat <- NULL

                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste0("contrast_L_lg2BaseMean_", as.vector(dfDGE[i, "comparison"])),
                    names(res)
                )

                names(res) <- gsub(
                    "padj",
                    paste0("contrast_L_padj_", as.vector(dfDGE[i, "comparison"])),
                    names(res)
                )


                # Remove all rows without a padj
                ## Drop genes with NA padj via a numeric -> character -> numeric round trip
                padj.col <- grep("padj", names(res))[1]
                res[, padj.col][is.na(res[, padj.col])] <- ""
                res <- res[res[, padj.col] != "", ]
                res[, padj.col] <- as.numeric(res[, padj.col])

                ## Add log10p column ##
                padj <- names(res)[grep("_padj_", names(res))]
                lg10p <- gsub("padj", "lg10p", padj)

                for (z in 1:length(padj)) {
                    preprocess <- as.numeric(res[, padj[z]])
                    minNum <- min(preprocess[preprocess != 0])
                    preprocess[preprocess == 0] <- minNum

                    # if (length(grep("padj_LRT", padj[i])) > 0){
                    #     preprocess <- as.numeric(res[,padj[z]])
                    #     minNum <- min(preprocess[preprocess != 0])
                    #     preprocess[preprocess == 0] <- minNum
                    # } else {
                    #     preprocess <- as.numeric(res[,padj[z]])
                    # }

                    temp <- -1 * log10(preprocess)
                    # temp[temp >= 50] = 50
                    res[, lg10p[z]] <- temp
                }

                col.vector <- c(
                    obj@parameterList$primaryAlignmentGeneID,
                    names(res)[grep("contrast", names(res))]
                )

                res <- res[, col.vector]

                ## Make all numeric columns numierc ##
                ## Make all numeric columns numierc ##
                res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)

                ###############################################################
                ## lg10p 0.00 > 0.001                                        ##
                # lg10pCol <- names(res)[grep("lg10p", names(res))]
                # logFCcol <- names(res)[grep("logFC", names(res))]
                #
                # res[,lg10pCol] <- res[,lg10pCol] + 0.001
                # res[res[,logFCcol] == 0, lg10pCol] <- 0

                ## Done                                                      ##
                ###############################################################

                res
            }, parallel = !isTRUE(obj@parameterList$parallelProcessing))

            ## Add to result array ##
            ## Accumulate LRT results; after the outer merge missing values become 0
            for (i in 1:nrow(dfDGE)) {
                res <- resList[[i]]
                if (nrow(obj@DEseq2LRTtable) == 0) {
                    obj@DEseq2LRTtable <- res
                } else {
                    obj@DEseq2LRTtable <- merge(
                        obj@DEseq2LRTtable,
                        res,
                        by.x = obj@parameterList$primaryAlignmentGeneID,
                        by.y = obj@parameterList$primaryAlignmentGeneID,
                        all = TRUE
                    )
                    obj@DEseq2LRTtable[is.na(obj@DEseq2LRTtable)] <- 0
                }


                ## Done adding to result collection                          ##
                ###############################################################
            }


            ####################################
            ## End for loop for LRT         ####
            ####################################
        }


        ## Done with LRT Analysis                                            ##
        #######################################################################

        return(obj)
    }
)

## Done LRT method                                                           ##
###############################################################################


###############################################################################
# (8c) do.differential.expresion.analysis                                     #
###############################################################################
#' Legacy stand-alone DESeq2 workflow (non-functional)
#'
#' @description
#' Legacy pre-bioLOGIC function intended to run sample-group, data-series,
#' custom and time-course LRTs plus pairwise comparisons for all `comp_`
#' columns, write one result file per test into a DESeq2 directory and combine
#' them with normalised counts into one summary table. In its current form it
#' always stops with an error (see Note); use [DGEanalysis()] and
#' [LRTanalysis()] instead.
#'
#' @param raw.counts.filt Numeric count matrix (genes x samples, columns named
#'   by `sample.id`). The default refers to itself and fails if the argument is
#'   not supplied.
#' @param DEseq2Dir Character, output directory. The default
#'   `paste0(localWorkDir, "DESeq2")` requires a global variable
#'   `localWorkDir`.
#' @param df.design Design data.frame with `sample.id`, `sample.group`,
#'   `dataseries`, `replicate` and `comp_`/`LRT_` columns. The default refers
#'   to itself and fails if the argument is not supplied.
#' @param gene.id Character, default `"ENSMUSG"`. Name of the gene ID column in
#'   the outputs.
#' @param batch.mode Logical, default `FALSE`. If `TRUE`, `replicate` is used as
#'   blocking factor; otherwise a unique dummy replicate per sample is created.
#' @param parallel Logical, default `FALSE`, passed to [DESeq2::DESeq()].
#' @param toBeNormalized Logical, default `TRUE`. Not used.
#' @param plotOutputDir Character, default `""`. Prefix for MA and PCA plot
#'   files.
#' @param doPCA Logical, default `TRUE`. Draw a PCA plot per comparison.
#' @param writePlotsToFile Logical, default `TRUE`. Write MA plots to PNG
#'   instead of the current device.
#' @param timeseries Logical, default `FALSE`. Add a time-course LRT (needs a
#'   `timepoint` column).
#' @param tempShellScriptVector Character vector, default empty. Documentation
#'   lines to which session information and the R commands are appended.
#' @return Intended: a list with `df.summary` (merged results and normalised
#'   counts) and `docuVector` (documentation lines). In practice the function
#'   does not return (error, see Note).
#' @details
#' Intended steps: reduce `df.design` to one row per sample; LRT over sample
#' groups, data series, each `LRT_` column and optionally time course; Wald
#' comparisons for each `comp_` column; read back all result files and merge
#' them with normalised counts.
#' @section Side effects:
#'   Attaches DESeq2 with `library(DESeq2)`. Creates `DEseq2Dir` if no
#'   directory whose path contains "DESeq2" exists below the working
#'   directory, then changes the working directory to it with `setwd()`
#'   without restoring it. Intended (unreachable) further effects: writes
#'   `DESeq2.results.<test>.txt` files and MA/PCA PNG files, and detaches
#'   DESeq2, genefilter, biomaRt, geneplotter, annotate, AnnotationDbi and
#'   RSQLite.
#' @note Always fails: the statement `if (length())` calls `length()` without
#'   an argument. Later code also uses objects not defined in the function
#'   (`obj`, `df.normCounts`, `dds`/`res` for the first LRT). The working
#'   directory has already been changed when the error occurs.
#' @examples
#' \dontrun{
#' # Legacy interface; errors in the current version.
#' resList <- do.differential.expression.analyis(
#'     raw.counts.filt = raw.counts.filt,
#'     DEseq2Dir = paste0(localWorkDir, "DESeq2"),
#'     df.design = df.design,
#'     gene.id = "ENSMUSG"
#' )
#' }
#' @seealso [DGEanalysis()], [LRTanalysis()]
#' @family DESeq2 analysis functions
#' @export
do.differential.expression.analyis <- function(
  raw.counts.filt = raw.counts.filt, # count data filename
  DEseq2Dir = paste0(localWorkDir, "DESeq2"), # directory for results
  df.design = df.design, # df.design
  gene.id = "ENSMUSG", # primary gene id after alignment
  batch.mode = FALSE,
  # if true, df.design needs to contain a 'replicate' column
  parallel = FALSE,
  toBeNormalized = TRUE, # TRUE if the dataset is to be normalized # False if a normalized matrix is provided
  plotOutputDir = "",
  doPCA = TRUE,
  writePlotsToFile = TRUE,
  timeseries = FALSE,
  tempShellScriptVector = as.vector(NULL, mode = "character")
) {
    ## NB: this function cannot complete: 'if (length())' below always errors, and later code uses undefined objects (obj, df.normCounts)
    #######################################
    # Differential gene expresion in DESEQ2#
    #######################################
    library(DESeq2)

    tempShellScriptVector <- c(
        tempShellScriptVector,
        paste0(capture.output(sessionInfo()), " \n")
    )

    # Reduce df.design to one row per sample; getting rid of separate R1/R2 rows
    sel.vec <- names(df.design)[grep("comp_", names(df.design))]

    if (length(grep("^FASTQ$", names(df.design))) == 0) {
        df.design[["FASTQ"]] <- df.design$sample.id
    }

    sel.vec <- c(
        sel.vec,
        "FASTQ",
        "sample.id",
        "sample.group",
        "dataseries",
        "replicate",
        names(df.design)[grep("^LRT_", names(df.design))]
    )

    # if (batch.mode){
    #     sel.vec <- c(
    #         sel.vec,
    #         "replicate"
    #     )
    #
    # }

    ## Add timeseries parameter ##
    if (timeseries) {
        sel.vec <- c(
            sel.vec,
            "timepoint"
        )
    }


    rmVec <- grep("LRT_", sel.vec)

    if (length(rmVec) > 0) {
        sel.vec <- sel.vec[-rmVec]
    }

    df.design <- unique(
        df.design[, sel.vec]
    )


    comparisons <- names(df.design)[grep("comp_", names(df.design))]
    ## list.dirs() is recursive from the working directory; setwd() below is never restored
    if (length(grep("DESeq2", list.dirs())) == 0) {
        dir.create(DEseq2Dir)
    }

    setwd(DEseq2Dir)

    ## Ensure that replicate is set ##
    if (!batch.mode) {
        df.design[["replicate"]] <- paste0("B", df.design$sample.id)
    }


    ###########################################################################
    ## Perform sample group LRT                                              ##


    ## Placeholder left from refactoring: length() without argument raises an error
    if (length()) {


        # Evaluate results
        res <- results(dds)
    }

    # Continue with the differential gene expression analysis
    res <- data.frame(res)
    res[[gene.id]] <- rownames(res)

    names(res) <- gsub("log2FoldChange", "LRT_logFC", names(res))

    res$LRT_logFC <- NULL
    res$stat <- NULL

    names(res) <- gsub(
        "padj",
        "contrast_G_padj_LRTsampleGroup",
        names(res)
    )


    # Remove all rows without a padj
    padj.col <- grep("padj", names(res))[1]
    res[, padj.col][is.na(res[, padj.col])] <- ""
    res <- res[res[, padj.col] != "", ]


    fn <- paste("DESeq2.results.LRTsampleGroup.txt", sep = "")

    # Select columns to carry forward
    col.vector <- gene.id
    col.vector <- append(
        col.vector,
        names(res)[grep("LRT", names(res))]
    )

    res <- res[, col.vector]

    write.table(res, fn, row.names = FALSE, sep = "\t")

    ## Done with sample LRT                                                  ##
    ###########################################################################

    ###########################################################################
    ## Perform replicate LRT                                                 ##

    ## Done with replicate LRT                                               ##
    ###########################################################################

    ###########################################################################
    ## Perform data-series LRT                                               ##
    if (length(unique(df.design$dataseries)) > 1) {
        if (batch.mode) {
            colData <- df.design[, c("sample.id", "dataseries", "replicate")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colData$sample.id <- NULL
            colnames(colData)[1] <- "condition"
            colData$condition <- as.factor(colData$condition)


            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.filt[, row.names(colData)],
                colData   = colData,
                design    = ~ replicate + condition
            )

            ## This will only take the condition parameter into account      ##
            ## This will answer to the question if any samples are different ##
            dds <- DESeq(
                dds,
                test = "LRT",
                parallel = parallel,
                reduced = ~replicate
            )
        } else {
            colData <- df.design[, c("sample.id", "dataseries")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colData$sample.id <- NULL
            colnames(colData)[1] <- "condition"
            colData$condition <- as.factor(colData$condition)

            ## This will now determine if the difference is explained by
            ## condition
            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.filt[, row.names(colData)],
                colData   = colData,
                design    = ~condition
            )

            ## This will only take the condition parameter into account      ##
            ## This will answer to the question if any samples are different ##
            dds <- DESeq(
                dds,
                test = "LRT",
                parallel = parallel,
                reduced = ~1
            )
        }


        # Evaluate results
        res <- results(dds)

        # Continue with the differential gene expression analysis
        res <- data.frame(res)
        res[[gene.id]] <- rownames(res)

        names(res) <- gsub("log2FoldChange", "LRT_logFC", names(res))
        res$LRT_logFC <- NULL

        names(res) <- gsub(
            "padj",
            "contrast_D_padj_LRTdataseries",
            names(res)
        )


        # Remove all rows without a padj
        padj.col <- grep("padj", names(res))[1]
        res[, padj.col][is.na(res[, padj.col])] <- ""
        res <- res[res[, padj.col] != "", ]


        fn <- paste("DESeq2.results.LRTdataseries.txt", sep = "")

        # Select columns to carry forward
        col.vector <- gene.id
        col.vector <- append(
            col.vector,
            names(res)[grep("LRT", names(res))]
        )

        res <- res[, col.vector]

        write.table(res, fn, row.names = FALSE, sep = "\t")
    }
    ## Done performing data-series_LRT
    ###########################################################################

    ###########################################################################
    ## Perform custon LRT (dfDesign "LRT_columns")                           ##
    LRTcols <- names(df.design)[grep("^LRT_", names(df.design))]

    if (length(LRTcols) > 0) {
        for (k in 1:length(LRTcols)) {
            if (batch.mode) {
                colData <- df.design[, c("sample.id", LRTcols[k], "replicate")]
                rownames(colData) <- as.vector(df.design$sample.id)
                colData$sample.id <- NULL
                colnames(colData)[1] <- "condition"
                colData$condition <- as.factor(colData$condition)


                dds <- DESeqDataSetFromMatrix(
                    countData = raw.counts.filt[, row.names(colData)],
                    colData   = colData,
                    design    = ~ replicate + condition
                )

                ## This will only take the condition parameter into account      ##
                ## This will answer to the question if any samples are different ##
                dds <- DESeq(
                    dds,
                    test = "LRT",
                    parallel = parallel,
                    reduced = ~replicate
                )
            } else {
                colData <- df.design[, c("sample.id", LRTcols[k])]
                rownames(colData) <- as.vector(df.design$sample.id)
                colData$sample.id <- NULL
                colnames(colData)[1] <- "condition"
                colData$condition <- as.factor(colData$condition)

                ## This will now determine if the difference is explained by
                ## condition
                dds <- DESeqDataSetFromMatrix(
                    countData = raw.counts.filt[, row.names(colData)],
                    colData   = colData,
                    design    = ~condition
                )

                ## This will only take the condition parameter into account      ##
                ## This will answer to the question if any samples are different ##
                dds <- DESeq(
                    dds,
                    test = "LRT",
                    parallel = parallel,
                    reduced = ~1
                )
            }


            # Evaluate results
            res <- results(dds)

            # Continue with the differential gene expression analysis
            res <- data.frame(res)
            res[[gene.id]] <- rownames(res)

            names(res) <- gsub("log2FoldChange", "LRT_logFC", names(res))

            res$LRT_logFC <- NULL
            res$stat <- NULL

            names(res) <- gsub(
                "padj",
                paste0("contrast_L_padj_", LRTcols[k]),
                names(res)
            )


            # Remove all rows without a padj
            padj.col <- grep("padj", names(res))[1]
            res[, padj.col][is.na(res[, padj.col])] <- ""
            res <- res[res[, padj.col] != "", ]


            fn <- paste("DESeq2.results.", LRTcols[k], ".txt", sep = "")

            # Select columns to carry forward
            col.vector <- gene.id
            col.vector <- append(
                col.vector,
                names(res)[grep("LRT", names(res))]
            )

            res <- res[, col.vector]

            write.table(res, fn, row.names = FALSE, sep = "\t")
        }
    }

    ## Done with sample LRT                                                  ##
    ###########################################################################

    ###########################################################################
    ## Perform timecourse LRT                                                ##
    if (timeseries) {
        if (batch.mode) {
            ## NB: 'data.series' is not a column of df.design (elsewhere 'dataseries')
            colData <- df.design[, c("data.series", "sample.id", "sample.group", "replicate", "timepoint")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colData$sample.id <- NULL
            colnames(colData)[1] <- "condition"
            colData$condition <- as.factor(colData$condition)


            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.filt[, row.names(colData)],
                colData   = colData,
                design    = ~ replicate + condition
            )
        } else {
            colData <- df.design[, c("sample.id", "sample.group", "dataseries", "timepoint")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colData$sample.id <- NULL

            colData$dataseries <- as.factor(colData$dataseries)
            colData$timepoint <- as.factor(colData$timepoint)

            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.filt[, row.names(colData)],
                colData = colData,
                design = ~ dataseries + timepoint + dataseries:timepoint
            )
        }

        ## This will only take the condition parameter into account ##
        dds <- DESeq(
            dds,
            test = "LRT",
            parallel = parallel,
            reduced = ~ dataseries + timepoint
        )

        # Evaluate results
        res <- results(dds)

        # Continue with the differential gene expression analysis
        res <- data.frame(res)
        res[[gene.id]] <- rownames(res)

        names(res) <- gsub("log2FoldChange", "contrast_0_logFC_timecourseLRT", names(res))


        names(res) <- gsub(
            "padj",
            "contrast_0_padj_timecourseLRT",
            names(res)
        )


        # Remove all rows without a padj
        padj.col <- grep("padj", names(res))[1]
        res[, padj.col][is.na(res[, padj.col])] <- ""
        res <- res[res[, padj.col] != "", ]


        fn <- paste("DESeq2.results.timecourseLRT.txt", sep = "")

        # Select columns to carry forward
        col.vector <- gene.id
        col.vector <- append(
            col.vector,
            names(res)[grep("LRT", names(res))]
        )

        res <- res[, col.vector]

        write.table(res, fn, row.names = FALSE, sep = "\t")
    }


    ## Done timecourse LRT                                                   ##
    ###########################################################################

    tempShellScriptVector <- c(
        tempShellScriptVector,
        "\n",
        "################################################################################",
        "\n",
        "## R-commands used for differential gene expression analysis:                 ##",
        "\n"
    )


    # Create individual comparisons after subsetting the raw counts table
    ######################
    ## Begin for loop   ##
    for (i in 1:length(comparisons)) {
        # Create col data data frame
        if (batch.mode) {
            colData <- df.design[, c("sample.id", "sample.group", "replicate")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colnames(colData)[1] <- "condition"
            # colnames(colData)[2] = "replicate"
            colData[, 1] <- as.factor(df.design[, comparisons[i]])
        } else {
            colData <- df.design[, c("sample.id", "sample.group")]
            rownames(colData) <- as.vector(df.design$sample.id)
            colnames(colData)[1] <- "condition"
            colData[, 1] <- as.factor(df.design[, comparisons[i]])
            colData$sample.group <- as.factor(colData$sample.group)
        }

        # Remove superflous rows from colData
        colData <- droplevels(data.frame(colData[colData$condition != "", ]))
        # colData$sample.group = NULL
        # Bring coldata rows in the same order as raw.counts.temp columns
        # colData = data.frame(colData[colnames(raw.counts.temp),])
        # colnames(colData)[1] = "condition"

        ## Order colData according to conditon
        ## e.g. 1_, 2_ if 1_ and 2_ prefix is set in condx column##
        colData <- colData[order(colData$condition), ]

        ## Extract order for col names ##
        contrasts <- sort(unique(df.design[, comparisons[i]]), decreasing = FALSE)
        contrasts <- contrasts[contrasts != ""]

        ## Remove order suffix
        colData$condition <- gsub("^1_", "", colData$condition)
        colData$condition <- gsub("^2_", "", colData$condition)
        contrasts <- gsub("^1_", "", contrasts)
        contrasts <- gsub("^2_", "", contrasts)

        # Create contrast vector
        # contrast.vector = c([condition],[1_diff.gene set, e.g. mt],[2_baseline, e.g. wt])


        # if (contrasts[2] != "scr"){
        #  contrasts = rev(contrasts)
        # }
        sel.col <- contrasts

        contrast.vector <- append("condition", contrasts)
        colName <- paste(contrasts, collapse = "_vs_")

        raw.counts.temp <- raw.counts.filt[, rownames(colData)]

        ## Make factor ##
        colData$condition <- as.factor(colData$condition)
        colData$sample.group <- as.factor(colData$sample.group)

        if (batch.mode) {
            colData$replicate <- as.factor(colData$replicate)
            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.temp[, row.names(colData)],
                colData   = colData,
                design    = ~ replicate + condition
            )

            ## Documentation ##
            colDataVec <- as.vector(NULL, mode = "character")
            ## NB: collapse is inside c(), so it becomes an extra element instead of collapsing
            colDataVec <- c(
                colDataVec,
                "\n",
                paste0(c("sample.id", colnames(colData), collapse = "\t")),
                "\n"
            )

            for (m in 1:nrow(colData)) {
                colDataVec <- c(
                    colDataVec,
                    "\n",
                    paste0(c(row.names(colData)[m], as.vector(t(colData[m, ]))), collapse = "\t"),
                    "\n"
                )
            }

            tempShellScriptVector <- c(
                tempShellScriptVector,
                "\n",
                "################################################################################",
                "\n",
                paste0("## DGE comparison ", colName, "                                            ##"),
                "\n",
                "dds <- DESeqDataSetFromMatrix(",
                "\n",
                "    countData = raw.counts.temp",
                "\n",
                "    colData   = colData",
                "\n",
                "    design    = ~ replicate + condition",
                "\n",
                ")",
                "\n",
                "\n",
                "DGE Input Matrix",
                colDataVec,
                "\n",
                "dds <- DESeq(dds)",
                "\n",
                "res <- results(dds, contrast = contrast.vector)",
                "\n"
            )
        } else {
            dds <- DESeqDataSetFromMatrix(
                countData = raw.counts.temp[, row.names(colData)],
                colData   = colData,
                design    = ~condition
            )

            ## Documentation ##
            colDataVec <- as.vector(NULL, mode = "character")
            colDataVec <- c(
                colDataVec,
                "\n",
                paste0(c("sample.id", colnames(colData), collapse = "\t")),
                "\n"
            )

            for (m in 1:nrow(colData)) {
                colDataVec <- c(
                    colDataVec,
                    paste0(c(row.names(colData)[m], as.vector(t(colData[m, ]))), collapse = "\t"),
                    "\n"
                )
            }

            tempShellScriptVector <- c(
                tempShellScriptVector,
                "\n",
                paste0("DGE comparison ", comparisons[i]),
                "\n",
                "dds <- DESeqDataSetFromMatrix(",
                "\n",
                "    countData = raw.counts.temp",
                "\n",
                "    colData   = colData",
                "\n",
                "    design    = ~ replicate + condition",
                "\n",
                ")",
                "\n",
                "\n",
                "DGE Input Matrix:",
                "\n",
                colDataVec,
                "\n",
                "dds <- DESeq(dds)",
                "\n",
                "res <- results(dds, contrast = contrast.vector)",
                "\n"
            )
        }

        # dds$condition <- factor(dds$condition, levels=contrasts)
        dds <- DESeq(dds)
        res <- results(dds, contrast = contrast.vector)
        # Create MA plot
        fn <- paste(plotOutputDir, "MA.plot.", comparisons[i], ".png", sep = "")

        if (writePlotsToFile) {
            png(fn, type = "cairo")
            print(plotMA(res, main = "DESeq2", ylim = c(-2, 2)))
        } else {
            plotMA(res, main = "DESeq2", ylim = c(-2, 2))
        }

        if (writePlotsToFile) {
            dev.off()
        }

        # Identify most variable genes in the dataset
        # Use sd(row)/mean(row)

        # Create PCA plot based on the most variable genes in the dataset
        if (doPCA) {
            ## NB: obj is not defined in this function
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- .bstTransform(obj@ObjDds, "vst")
            } else {
                rld <- .bstTransform(obj@ObjDds, "rlog")
            }

            fn <- paste(plotOutputDir, "PCA_plot.", comparisons[i], ".png", sep = "")

            png(fn, type = "cairo")
            print(plotPCA(rld, intgroup = c("condition")))
            dev.off()
        }
        #######################################################################

        # Continue with the differential gene expression analysis
        res <- data.frame(res)
        names(res) <- paste(names(res), colName, sep = "_")
        res[[gene.id]] <- rownames(res)

        names(res) <- gsub("log2FoldChange", "logFC", names(res))
        names(res) <- gsub(
            "logFC",
            paste("contrast_", i, "_logFC", sep = ""),
            names(res)
        )

        names(res) <- gsub(
            "padj",
            paste("contrast_", i, "_padj", sep = ""),
            names(res)
        )

        names(res) <- gsub(
            "stat",
            paste("contrast_", i, "_stat", sep = ""),
            names(res)
        )

        # Remove all rows without a padj
        padj.col <- grep("padj", names(res))[1]
        res[, padj.col][is.na(res[, padj.col])] <- ""
        res <- res[res[, padj.col] != "", ]

        fn <- paste("DESeq2.results.", comparisons[i], ".txt", sep = "")

        # Select columns to carry forward
        col.vector <- gene.id
        col.vector <- append(
            col.vector,
            names(res)[grep("contrast", names(res))]
        )

        res <- res[, col.vector]

        write.table(res, fn, row.names = FALSE, sep = "\t")
    }
    #########################
    ## End for loop      ####
    #########################

    ###############################################################################
    # Preparing a single result table for all comparisons                          #
    ###############################################################################
    setwd(DEseq2Dir)

    ## Add LRT ##
    if (length(unique(df.design$dataseries)) > 1) {
        comparisons <- c(
            comparisons,
            "LRTsampleGroup",
            "LRTdataseries",
            names(df.design)[grep("LRT_", names(df.design))]
        )
    } else {
        comparisons <- c(
            comparisons,
            "LRTsampleGroup",
            names(df.design)[grep("LRT_", names(df.design))]
        )
    }

    ## Add timecourse LRT ##
    if (timeseries) {
        comparisons <- c(
            comparisons,
            "timecourseLRT"
        )
    }

    for (i in 1:length(comparisons)) {
        fn <- paste("DESeq2.results.", comparisons[i], ".txt", sep = "")
        df.temp <- read.delim(fn, header = TRUE, sep = "\t")

        if (i > 1) {
            df.summary <- merge(
                df.summary,
                df.temp,
                by.x = gene.id,
                by.y = gene.id,
                all = TRUE
            )
        } else {
            df.summary <- df.temp
        }
    }


    # Set all na p values in df.summary to 1
    p.val <- names(df.summary)[grep("padj", names(df.summary))]
    for (k in 1:length(p.val)) {
        df.summary[is.na(df.summary[, p.val[k]]), p.val[k]] <- 1
    }

    # Set all others to "
    df.summary[is.na(df.summary)] <- ""
    # Prepare norm counts section
    ## NB: df.normCounts is not defined in this function
    names(df.normCounts) <- ifelse(
        substr(
            names(df.normCounts),
            1,
            1
        ) == "X",
        substr(names(df.normCounts), 2, 1000),
        names(df.normCounts)
    )

    names(df.normCounts) <- gsub("[.]", "_", names(df.normCounts))
    names(df.normCounts) <- paste("norm_counts", names(df.normCounts), sep = "_")
    df.normCounts[[gene.id]] <- row.names(df.normCounts)

    # Remove all rows with 0 counts ##
    df.summary <- merge(
        df.summary,
        df.normCounts,
        by.x = gene.id,
        by.y = gene.id
    )

    df.summary[is.na(df.summary)] <- ""


    ## Cleaning up unloading package and namespace to not interfere with
    # Rmysql
    ## Detach DESeq2 and related namespaces to avoid clashes with RMySQL/RSQLite
    detach("package:DESeq2", unload = TRUE)
    unloadNamespace("DESeq2")

    ## Remove RSQLite DDI drivers ##
    unloadNamespace("genefilter")
    unloadNamespace("biomaRt")
    unloadNamespace("geneplotter")
    unloadNamespace("annotate")
    unloadNamespace("AnnotationDbi")
    unloadNamespace("RSQLite")

    returnList <- list(
        "df.summary" = df.summary,
        "docuVector" = tempShellScriptVector
    )

    return(returnList)
}

## Done
##########################################

###############################################################################
## Function loadDESeq2outputFromFile                                         ##


## Function load DGE results from file
#' Load externally computed DESeq2 results into a bioLOGIC object
#'
#' @description
#' Reads all DESeq2 `results()` tables (`.txt`, tab-separated) from a
#' directory, renames their columns to the house `contrast_` convention and
#' stores them in `DEseq2contrastTable` (DGE mode) or `DEseq2LRTtable` (LRT
#' mode). Part B: used when the DESeq2 analysis was run outside the package.
#'
#' @param Obio A `bioLOGIC` object with `dfGeneAnnotation` and
#'   `parameterList` entries `primaryAlignmentGeneID` and `geneIDcolumn`.
#' @param DEseq2resultDir Character, directory containing the result files.
#'   The default `"Obio@parameterList$DEseq2External_DGE"` is a placeholder
#'   string that must be replaced by the actual path.
#' @param replace Logical, default `FALSE`. If `TRUE` the target table is
#'   replaced; otherwise the new table is merged (outer join, missing values
#'   set to 0) with existing content.
#' @param mode `"DGE"`, `"LRT"` or `NULL` (default). If `NULL`, mode is `"LRT"`
#'   only when `DEseq2resultDir` is exactly the string
#'   `"DEseq2External_LRT"`, otherwise `"DGE"`.
#' @return The modified `bioLOGIC` object. The contrast name `<name>` is the
#'   file name without `.txt`; file `i` gives, in DGE mode, columns
#'   `contrast_Di_lg2BaseMean_<name>`, `contrast_Di_logFC_<name>`,
#'   `contrast_Di_padj_<name>` and `contrast_Di_lg10p_<name>` in
#'   `DEseq2contrastTable`; in LRT mode `contrast_L_lg2BaseMean_<name>`,
#'   `contrast_L_padj_<name>` and `contrast_L_lg10p_<name>` in
#'   `DEseq2LRTtable`. The first column is the gene ID
#'   (`primaryAlignmentGeneID`).
#' @details
#' * Each file must have columns `baseMean`, `log2FoldChange`, `lfcSE`,
#'   `pvalue`, `padj` and a `gene_id` column (or gene IDs as row names);
#'   otherwise the function stops.
#' * Duplicated gene IDs are removed, `NA` values set to 0, genes with
#'   baseMean 0 removed and baseMean log2-transformed.
#' * padj of 0 is replaced by the smallest non-zero padj before `-log10()`.
#'   lfcSE and pvalue are not kept.
#' * Files are combined with an outer merge (missing values 0); genes whose
#'   numeric columns sum to 0 are removed.
#' @section Side effects:
#'   Reads files from `DEseq2resultDir`. Prints a message naming the slot that
#'   was filled.
#' @note `NA` padj values are set to 0 before the padj filter, so genes without
#'   adjusted p-value are kept with padj 0 (maximal `lg10p`). The directory must
#'   contain at least one `.txt` file, and `geneIDcolumn` must be a column of
#'   `dfGeneAnnotation`.
#' @examples
#' \dontrun{
#' Obio <- loadDESeq2outputFromFile(
#'     Obio = Obio,
#'     DEseq2resultDir = Obio@parameterList$DEseq2External_DGE,
#'     replace = FALSE,
#'     mode = "DGE"
#' )
#' }
#' @seealso [DGEanalysis()], [LRTanalysis()]
#' @family DESeq2 analysis functions
#' @export
loadDESeq2outputFromFile <- function(
  Obio,
  DEseq2resultDir = "Obio@parameterList$DEseq2External_DGE",
  replace = FALSE,
  mode = NULL # Can be DGE or LRT
) {
    if (is.null(mode)) {
        ## Compares the literal string, not a path: 'LRT' only if DEseq2resultDir is exactly 'DEseq2External_LRT'
        if (DEseq2resultDir == "DEseq2External_LRT") {
            mode <- "LRT"
        } else {
            mode <- "DGE"
        }
    }

    allfiles <- paste0(DEseq2resultDir, "/", list.files(DEseq2resultDir))
    ## '.txt' is a regular expression ('.' matches any character)
    allfiles <- allfiles[grep(".txt", allfiles)]
    allfiles <- gsub("//", "/", allfiles)
    contrastNames <- gsub(gsub("//", "/", paste0(DEseq2resultDir, "/")), "", allfiles)
    contrastNames <- gsub(".txt", "", contrastNames)
    ###############################################################################
    ## For this project only: Add ENSMUSG column                                 ##
    ## dfAnno is not used further, but this fails if geneIDcolumn is missing from dfGeneAnnotation
    dfAnno <- Obio@dfGeneAnnotation
    dfAnno <- unique(
        Obio@dfGeneAnnotation[, c(Obio@parameterList$primaryAlignmentGeneID, Obio@parameterList$geneIDcolumn)]
    )

    ## Done adding ENSMUSG column                                                ##
    ###############################################################################
    for (i in 1:length(allfiles)) {
        colName <- contrastNames[i]
        res <- read.delim(allfiles[i], header = T, sep = "\t")


        ## In case gene_ids were saved in row names
        ## Use row names as gene_id when there is no gene_id column (row.names<- errors on duplicated gene_id)
        pos <- grep("gene_id", names(res))
        if (length(pos) == 0) {
            res[["gene_id"]] <- row.names(res)
        } else if (length(pos) == 1) {
            row.names(res) <- res$gene_id
        }

        ################################
        ## This project only


        selVec <- c("gene_id", "baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")

        if (!sum(selVec %in% names(res)) == length(selVec)) {
            stop(paste0("Check DESeq2 input files. Mandantory columns: ", paste0(selVec, collapse = ", ")))
        }

        res <- unique(res[, selVec])

        res <- res[!(duplicated(res[, "gene_id"])), ]
        ## NB: NA padj become 0 here and are later treated as most significant
        res[is.na(res)] <- 0
        res <- res[res$baseMean > 0, ]
        res$baseMean <- log2(res$baseMean)
        ## Done
        ################################


        # row.names(res) <- res[,Obio@parameterList$primaryAlignmentGeneID]

        ## Suffix every column with the contrast (file) name, except gene_id
        names(res) <- paste(names(res), colName, sep = "_")
        names(res) <- gsub(paste0("gene_id_", colName), "gene_id", names(res))
        names(res) <- gsub("^gene_id$", Obio@parameterList$primaryAlignmentGeneID, names(res))
        # res[[Obio@parameterList$primaryAlignmentGeneID]] = rownames(res)

        ## log2 the base mean for lrt applications


        if (mode == "DGE") {
            names(res) <- gsub("log2FoldChange", "logFC", names(res))
            names(res) <- gsub(
                "logFC",
                paste("contrast_D", i, "_logFC", sep = ""),
                names(res)
            )

            names(res) <- gsub(
                "padj",
                paste("contrast_D", i, "_padj", sep = ""),
                names(res)
            )

            names(res) <- gsub(
                "stat",
                paste("contrast_D", i, "_stat", sep = ""),
                names(res)
            )

            names(res) <- gsub(
                "baseMean",
                paste("contrast_D", i, "_lg2BaseMean", sep = ""),
                names(res)
            )

            # Remove all rows without a padj
            padj.col <- grep("padj", names(res))[1]
            res[, padj.col][is.na(res[, padj.col])] <- ""
            res <- res[res[, padj.col] != "", ]
            res[, padj.col] <- as.numeric(res[, padj.col])

            ## Add log10p column ##
            padj <- names(res)[grep("_padj_", names(res))]
            lg10p <- gsub("padj", "lg10p", padj)

            for (z in 1:length(padj)) {
                preprocess <- as.numeric(res[, padj[z]])
                minNum <- min(preprocess[preprocess != 0])
                preprocess[preprocess == 0] <- minNum

                # if (length(grep("padj_LRT", padj[i])) > 0){
                #     preprocess <- as.numeric(res[,padj[z]])
                #     minNum <- min(preprocess[preprocess != 0])
                #     preprocess[preprocess == 0] <- minNum
                # } else {
                #     preprocess <- as.numeric(res[,padj[z]])
                # }

                temp <- -1 * log10(preprocess)
                # temp[temp >= 50] = 50
                res[, lg10p[z]] <- temp
            }

            col.vector <- c(
                Obio@parameterList$primaryAlignmentGeneID,
                names(res)[grep("contrast", names(res))]
            )

            res <- res[, col.vector]

            ## Make all numeric columns numeric ##
            res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)
        }

        if (mode == "LRT") {
            # res[[Obio@parameterList$primaryAlignmentGeneID]] = rownames(res)
            res$stat <- NULL

            names(res) <- gsub(
                "baseMean",
                paste0("contrast_L_lg2BaseMean_"),
                names(res)
            )
            names(res) <- gsub(
                "padj",
                paste0("contrast_L_padj_"),
                names(res)
            )
            # Remove all rows without a padj
            padj.col <- grep("padj", names(res))[1]
            res[, padj.col][is.na(res[, padj.col])] <- ""
            res <- res[res[, padj.col] != "", ]
            res[, padj.col] <- as.numeric(res[, padj.col])
            ## Add log10p column ##
            padj <- names(res)[grep("_padj_", names(res))]
            lg10p <- gsub("padj", "lg10p", padj)
            for (z in 1:length(padj)) {
                preprocess <- as.numeric(res[, padj[z]])
                minNum <- min(preprocess[preprocess != 0])
                preprocess[preprocess == 0] <- minNum
                # if (length(grep("padj_LRT", padj[i])) > 0){
                #     preprocess <- as.numeric(res[,padj[z]])
                #     minNum <- min(preprocess[preprocess != 0])
                #     preprocess[preprocess == 0] <- minNum
                # } else {
                #     preprocess <- as.numeric(res[,padj[z]])
                # }
                temp <- -1 * log10(preprocess)
                # temp[temp >= 50] = 50
                res[, lg10p[z]] <- temp
            }
            col.vector <- c(
                Obio@parameterList$primaryAlignmentGeneID,
                names(res)[grep("contrast", names(res))]
            )
            res <- res[, col.vector]
            ## Make all numeric columns numierc ##
            ## Make all numeric columns numierc ##
            res[, grep("contrast_", names(res))] <- apply(res[, grep("contrast_", names(res))], 2, as.numeric)
        } # end LRT mode

        if (i == 1) {
            dfContrastTable <- res
        } else {
            dfContrastTable <- merge(
                dfContrastTable,
                res,
                by.x = Obio@parameterList$primaryAlignmentGeneID,
                by.y = Obio@parameterList$primaryAlignmentGeneID,
                all = TRUE
            )
            dfContrastTable[is.na(dfContrastTable)] <- 0
        }
    }


    # head(dfContrastTable)

    ## Remove genes whose numeric columns sum to 0
    dfContrastTable <- dfContrastTable[rowSums(dfContrastTable[, 2:ncol(dfContrastTable)]) != 0, ]
    ## '__' arises in LRT mode from 'contrast_L_padj_' + '_<name>'
    names(dfContrastTable) <- gsub("__", "_", names(dfContrastTable))

    ## Store in the LRT or DGE slot; replace = FALSE merges with existing results
    if (mode == "LRT") {
        if (replace) {
            Obio@DEseq2LRTtable <- data.frame(NULL)
            Obio@DEseq2LRTtable <- dfContrastTable
        } else if (nrow(Obio@DEseq2LRTtable) > 0) {
            Obio@DEseq2LRTtable <- merge(
                Obio@DEseq2LRTtable,
                dfContrastTable,
                by.x = Obio@parameterList$primaryAlignmentGeneID,
                by.y = Obio@parameterList$primaryAlignmentGeneID,
                all = TRUE
            )
            Obio@DEseq2LRTtable[is.na(Obio@DEseq2LRTtable)] <- 0
        } else {
            Obio@DEseq2LRTtable <- dfContrastTable
        }
    }

    if (mode == "DGE") {
        if (replace) {
            Obio@DEseq2contrastTable <- data.frame(NULL)
            Obio@DEseq2contrastTable <- dfContrastTable
        } else if (nrow(Obio@DEseq2contrastTable) > 0) {
            Obio@DEseq2contrastTable <- merge(
                Obio@DEseq2contrastTable,
                dfContrastTable,
                by.x = Obio@parameterList$primaryAlignmentGeneID,
                by.y = Obio@parameterList$primaryAlignmentGeneID,
                all = TRUE
            )
            Obio@DEseq2contrastTable[is.na(Obio@DEseq2contrastTable)] <- 0
        } else {
            Obio@DEseq2contrastTable <- dfContrastTable
        }
    }


    if (mode == "LRT") {
        print("DESeq2 results loaded into Obio@DEseq2LRTtable")
    } else {
        print("DESeq2 results loaded into Obio@DEseq2contrastTable")
    }

    return(Obio)
}
## Done with function                                                        ##
###############################################################################
