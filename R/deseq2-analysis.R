###############################################################################
## Create dds base object                                                    ##
#' @title createDdsObject
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @import DESeq2
#' @export
#'
#'
setGeneric(
    name = "createDdsObject",
    def = function(obj, saveDEseq2output = FALSE) {
        library(DESeq2)

        if (length(obj@parameterList$batchMode) == 0) {
            obj@parameterList$batchMode <- FALSE
        }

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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
        if (!is.null(obj@ObjDds)) {
            library(DESeq2)
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- DESeq2::varianceStabilizingTransformation(obj@ObjDds)
            } else {
                rld <- DESeq2::rlog(obj@ObjDds)
            }

            #########################################################################
            ## Create row variance df                                              ##

            # Rowvars definition https://www.rdocumentation.org/packages/metaMA/versions/3.1.2/topics/rowVars

            DEseq2RV <- rowVars(assay(rld))
            assign(rowNameID, names(rld))

            dfRvAdd <- data.frame(
                DEseq2RV,
                get(obj@parameterList$primaryAlignmentGeneID)
            )
            names(dfRvAdd) <- c("DEseq2RV", rowNameID)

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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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

        if (obj@parameterList$batchMode) {
            library(limma)

            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                mPCA <- removeBatchEffect(assay(DESeq2::varianceStabilizingTransformation(obj@ObjDds)), obj@ObjDds$replicate)
            } else {
                mPCA <- removeBatchEffect(assay(rlog(obj@ObjDds)), obj@ObjDds$replicate)
            }


            pca <- prcomp(t(mPCA))

            # rld <- rlog(ddsPCA, blind=FALSE)
        } else {
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- DESeq2::varianceStabilizingTransformation(obj@ObjDds)
            } else {
                rld <- rlog(obj@ObjDds)
            }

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
        dfPcaGenes <- data.frame(pcaGenes$x)
        dfPcaGenes[[obj@parameterList$primaryAlignmentGeneID]] <- row.names(dfPcaGenes)

        dfLoad <- pcaGenes$rotation
        dfLoad <- t(dfLoad)

        dfBase <- data.frame(dfBase)

        #######################################################################
        ## helper function                                                   ##

        determinePCAloadings <- function(lmFitDim = "lmFitDim",
                                         dfBase = "dfBase",
                                         primary.alignment.gene.id = "primary.alignment.gene.id") {
            for (i in 1:ncol(dfBase)) {
                corVar <- names(dfBase)[i]
                regression_formula <- as.formula(paste0("pcaGenes$x[,", lmFitDim, "]~", corVar))
                fit <- lm(regression_formula, data = dfBase)
                # summary(fit)
                p.value <- summary(fit)$coefficients[corVar, "Pr(>|t|)"]
                estimate <- summary(fit)$coefficients[corVar, "Estimate"]
                intercept <- summary(fit)$coefficients[grep("Intercept", row.names(summary(fit)$coefficients)), "Estimate"]
                rsquared <- summary(fit)$r.squared

                new.row <- data.frame(p.value, estimate, intercept, rsquared)

                row.names(new.row) <- corVar
                if (i != 1) {
                    dfRes <- rbind(dfRes, new.row)
                } else {
                    dfRes <- new.row
                }
            }

            dfRes <- dfRes[order(dfRes$p.value, decreasing = FALSE), ]
            dfRes[["padj"]] <- p.adjust(dfRes$p.value, method = "BH")
            names(dfRes) <- paste0(names(dfRes), ".PCA", lmFitDim)
            dfRes[[primary.alignment.gene.id]] <- row.names(dfRes)


            ## Add log10p column ##
            padj <- names(dfRes)[grep("padj", names(dfRes))]
            lg10p <- gsub("padj", "lg10p", padj)

            for (z in 1:length(padj)) {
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
        obj <- createPCAloadingPlots(obj)

        return(obj)
    }
)

## Done with pca method                                                      ##
###############################################################################


###############################################################################
## PCA Method                                                                ##
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
        library(gplots)
        library(RColorBrewer)
        library(lattice)
        library(genefilter)


        ###########################################################################
        ## Create variation estimation                                           ##

        library(tidyr)
        library(ggplot2)

        designColSelector <- unique(c(designColSelector, "sample.id"))

        if (length(unique(obj@dfDesign$sample.id)) > 50) {
            rld <- DESeq2::varianceStabilizingTransformation(obj@ObjDds)
        } else {
            rld <- rlog(obj@ObjDds)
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
                if (obj@parameterList$batchMode) {
                    selCols <- c("sample.id", "sample.group", "replicate", DGEdesignCols[i])
                    designFormula <- as.formula("~ replicate + condition")
                } else {
                    selCols <- c("sample.id", "sample.group", DGEdesignCols[i])
                    designFormula <- as.formula("~ condition")
                }

                colData <- unique(obj@dfDesign[, selCols])
                rownames(colData) <- as.vector(colData$sample.id)
                colnames(colData)[1] <- "condition"
                colData[, 1] <- colData[, DGEdesignCols[i]]


                if (obj@parameterList$batchMode) {
                    colData$replicate <- as.factor(colData$replicate)
                }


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

                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste("contrast_", i, "_lg2BaseMean", sep = ""),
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title DGEanalysis
#'
#' @description Method description
#' @param obj A biologic object
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "DGEanalysis",
    def = function(obj,
                   createNewResultTable = TRUE,
                   saveDEseq2outputForEachComparison = FALSE) {
        #######################################################################
        ##  Start with DGE analysis                                          ##
        # obj@dfModel$comparison <- levels(droplevels(obj@dfModel$comparison))
        dfDGE <- obj@dfModel

        dfDGE <- dfDGE[dfDGE$test == "Wald", ]


        #######################################################################
        ## Ensure result table slot is reset                                 ##
        if (createNewResultTable) {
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
            for (i in 1:nrow(dfDGE)) {
                designFormula <- as.formula(as.vector(dfDGE[i, "model"]))
                addCols <- as.vector(dfDGE[i, "model"])
                addCols <- gsub("~", "", addCols)
                addCols <- unlist(strsplit(addCols, "[+]"))
                addCols <- gsub(" ", "", addCols)
                addCols <- sapply(addCols, function(x) unlist(strsplit(x, ":")))
                addCols <- unique(Reduce(c, addCols))

                addCols <- addCols[addCols != "condition"]

                selCols <- c("sample.id", as.vector(dfDGE[i, "comparisonID"]), addCols, "sample.group")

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


                contrasts <- sort(as.vector(unique(colData[, "condition"])), decreasing = FALSE)
                contrasts <- contrasts[contrasts != "rest"]
                contrasts <- contrasts[contrasts != ""]

                colData$condition <- gsub("^1_", "", colData$condition)
                colData$condition <- gsub("^2_", "", colData$condition)


                fCols <- c("condition", addCols)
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

                res$baseMean <- log2(res$baseMean)
                names(res) <- gsub(
                    "baseMean",
                    paste("contrast_", i, "_lg2BaseMean", sep = ""),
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


                ## Add to result array ##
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
        dfDGE <- dfDGE[dfDGE$test == "LRT", ]

        if (nrow(dfDGE) > 0) {
            for (i in 1:nrow(dfDGE)) {
                designFormula <- as.formula(as.vector(dfDGE[i, "model"]))
                addCols <- as.vector(dfDGE[i, "model"])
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
            if (length(unique(obj@dfDesign$sample.id)) > 50) {
                rld <- DESeq2::varianceStabilizingTransformation(obj@ObjDds)
            } else {
                rld <- rlog(obj@ObjDds)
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


#' @title loadDESeq2outputFromFile
#'
#' @description This function creates a settings file for a biologic data visualization project.
#' @param Obio biologic object
#' @param DEseq2resultDir Path to DEseq2 results(dds) output directory. Make sure the last character is a /
#' @param mode LRT or DGE
#' @return Obio
#' @export
#'
############################################################
## Function load DGE results from file
loadDESeq2outputFromFile <- function(
  Obio,
  DEseq2resultDir = "Obio@parameterList$DEseq2External_DGE",
  replace = FALSE,
  mode = NULL # Can be DGE or LRT
) {
    if (is.null(mode)) {
        if (DEseq2resultDir == "DEseq2External_LRT") {
            mode <- "LRT"
        } else {
            mode <- "DGE"
        }
    }

    allfiles <- paste0(DEseq2resultDir, "/", list.files(DEseq2resultDir))
    allfiles <- allfiles[grep(".txt", allfiles)]
    allfiles <- gsub("//", "/", allfiles)
    contrastNames <- gsub(gsub("//", "/", paste0(DEseq2resultDir, "/")), "", allfiles)
    contrastNames <- gsub(".txt", "", contrastNames)
    ###############################################################################
    ## For this project only: Add ENSMUSG column                                 ##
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
        res[is.na(res)] <- 0
        res <- res[res$baseMean > 0, ]
        res$baseMean <- log2(res$baseMean)
        ## Done
        ################################


        # row.names(res) <- res[,Obio@parameterList$primaryAlignmentGeneID]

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

    dfContrastTable <- dfContrastTable[rowSums(dfContrastTable[, 2:ncol(dfContrastTable)]) != 0, ]
    names(dfContrastTable) <- gsub("__", "_", names(dfContrastTable))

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
