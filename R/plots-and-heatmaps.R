## Done creating dds base object and norm counts table                       ##
###############################################################################

#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "createPCAloadingPlots",
    def = function(obj) {
        library(ggplot2)
        contrast_P_lg10p_PCA <- names(obj@dfPCAgenes)[grep("contrast_P_lg10p_PCA", names(obj@dfPCAgenes))]
        plotTask <- gsub("contrast_P_lg10p_", "", contrast_P_lg10p_PCA)

        dfAnno <- unique(obj@dfGeneAnnotation[, c(obj@parameterList$primaryAlignmentGeneID, obj@parameterList$geneIDcolumn)])
        dfAnno <- dfAnno[dfAnno[, obj@parameterList$primaryAlignmentGeneID] %in% obj@dfPCAgenes[, obj@parameterList$primaryAlignmentGeneID], ]

        dfPlot <- merge(
            obj@dfPCAgenes,
            dfAnno,
            by.x = obj@parameterList$primaryAlignmentGeneID,
            by.y = obj@parameterList$primaryAlignmentGeneID,
            all = TRUE
        )
        dfPlot[is.na(dfPlot)] <- ""
        dfPlot[dfPlot[, obj@parameterList$geneIDcolumn] == "", obj@parameterList$geneIDcolumn] <- dfPlot[dfPlot[, obj@parameterList$geneIDcolumn] == "", obj@parameterList$primaryAlignmentGeneID]

        for (i in 1:length(plotTask)) {
            plotName <- paste0(plotTask[i], "_PCA_fitting")
            cols <- c(obj@parameterList$geneIDcolumn, names(dfPlot)[grep(paste0(plotTask[i], "$"), names(dfPlot))])
            dfPlotSel <- unique(dfPlot[, cols])
            names(dfPlotSel) <- gsub(plotTask[i], "PCA", names(dfPlotSel))
            dfPlotSel <- dfPlotSel[order(dfPlotSel$r2_PCA, decreasing = TRUE), ]


            tryCatch(
                {
                    obj@plotCollection[[plotName]] <- ggplot(
                        data = dfPlotSel,
                        aes(
                            x = contrast_P_PCA_estimatePCA,
                            y = contrast_P_lg10p_PCA,
                            size = r2_PCA,
                            alpha = I(r2_PCA)
                        )
                    ) +
                        geom_point() +
                        labs(title = plotTask[i], x = "Estimate", y = "-log10(padjust)") +
                        theme(
                            axis.text.y = element_text(size = 8),
                            axis.text.x = element_text(size = 8),
                            axis.title.y = element_text(size = 8),
                            axis.title.x = element_text(size = 8),
                            axis.line = element_line(colour = "black"),
                            panel.border = element_rect(colour = "black", fill = NA, size = 1),
                            plot.title = element_text(hjust = 0.5, size = 12)
                        )
                },
                error = function(c) "Plot error",
                warning = function(c) "warning",
                message = function(c) "message"
            )
        }
        return(obj)
    }
)


## Done creating estimation variation                                    ##
###########################################################################

###########################################################################
## Create sample dendrogram                                              ##
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "createSampleDendrogram",
    def = function(obj,
                   Ntop4pca = 500,
                   plotname = "dendrogram") {
        library(ggdendro)
        ###########################################################################
        ## Create dendrogram                                                     ##

        if (length(unique(obj@dfDesign$sample.id)) > 50) {
            rld <- DESeq2::varianceStabilizingTransformation(obj@ObjDds)
        } else {
            rld <- rlog(obj@ObjDds)
        }

        rv <- rowVars(assay(rld))
        select <- order(rv, decreasing = TRUE)[seq_len(Ntop4pca)]

        normCounts <- (assay(rld)[select, ])

        c <- cor(as.matrix(normCounts), method = "pearson")
        d <- as.dist(1 - c)
        hr <- hclust(d, method = "ward.D", members = NULL)

        # tryCatch({
        # obj@plotCollection[[plotname]] <- ggdendrogram(
        #     hr,
        #     rotate = TRUE,
        #     size = 4,
        #     theme_dendro = FALSE,
        #     color = "tomato"
        #     ) +  theme(
        #         axis.text.y   = element_text(size=8),
        #         axis.text.x   = element_text(size=8),
        #         axis.title.y  = element_text(size=8),
        #         axis.title.x  = element_text(size=8),
        #         axis.line = element_line(colour = "black"),
        #         panel.border = element_rect(colour = "black", fill=NA, size=1),
        #         plot.title = element_text(hjust = 0.5, size = 12)
        #     )
        # },
        # error = function(c) "Plot error",
        # warning = function(c) "warning",
        # message = function(c) "message"
        #
        # )


        return(obj)
    }
)


##                                                                           ##
###############################################################################


###############################################################################
## (46) selectHeatmapGenes()                                                 ##
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
selectHeatmapGenes <- function(
  dfData = "df.summary",
  selCol = "logFC",
  cutOff = 0.75,
  pSelCol = "padj",
  pCutOff = 1,
  zeroOneCol = "logFC_cut_off",
  geneID = "hgnc_symbol"
) {
    dfData[[zeroOneCol]] <- 0
    cols <- names(dfData)[grep(selCol, names(dfData))]
    pCols <- names(dfData)[grep(pSelCol, names(dfData))]

    pos <- grep(zeroOneCol, cols)
    if (length(pos) > 0) {
        cols <- cols[-pos]
    }

    for (i in 1:length(cols)) {
        if (pCutOff == 1) {
            dfData[, zeroOneCol] <- ifelse(
                ((dfData[, cols[i]] > cutOff) | (dfData[, cols[i]] < -1 * cutOff)),
                dfData[, zeroOneCol] + 1,
                dfData[, zeroOneCol] + 0
            )
        } else {
            dfData[, zeroOneCol] <- ifelse(
                ((((dfData[, cols[i]] > cutOff) | (dfData[, cols[i]] < -1 * cutOff))) &
                    (dfData[, pCols[i]] < pCutOff)),
                dfData[, zeroOneCol] + 1,
                dfData[, zeroOneCol] + 0
            )
        }
    }

    dfData[dfData[, zeroOneCol] > 1, zeroOneCol] <- 1

    count <- nrow(
        unique(dfData[dfData[, zeroOneCol] > 0, c(zeroOneCol, geneID)])
    )


    print(paste0(count, " genes selected."))

    return(dfData)
}

## End of function (46)                                                      ##
###############################################################################

###############################################################################
## Make heatmap                                                              ##
###############################################################################
# Make heatmap function                                                       #
###############################################################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
make.hm <- function(
  m.df1,
  filename = "heatmap",
  k.number = 10,
  n.colors = 1000,
  hclust.method = "complete",
  dist.method = "euclidean",
  main = "",
  Colv = TRUE,
  showRowNames = FALSE,
  showColNames = TRUE,
  plotSeparationLines = FALSE
) {
    library(RColorBrewer)
    library(gplots)

    hclustfunc <- function(x) hclust(x, method = hclust.method)

    distfunc <- function(x) dist(x, method = dist.method)

    d <- distfunc(m.df1)

    fit <- hclustfunc(d)

    clusters <- cutree(fit, k = k.number)

    nofclust.height <- length(unique(as.vector(clusters)))

    a <- max(abs(m.df1))

    breaks <- seq((-1 * a), a, length.out = n.colors)


    ## Retired 20180228 ##
    # hmcols <- colorRampPalette(c("blue", "white", "red"))(n = (length(breaks) - 1))
    ## Start New:
    # blueWhiteRedVec <- rev(
    #    colorRampPalette(brewer.pal(9, "RdBu"))(3)
    # )

    blueWhiteRedVec <- c("#3060cf", "#fffbbc", "#c4463a")

    hmcols <- colorRampPalette(
        blueWhiteRedVec
    )(n = (length(breaks) - 1))

    selcol <- colorRampPalette(brewer.pal(12, "Set3"))
    selcol2 <- colorRampPalette(brewer.pal(9, "Set1"))
    clustcol.height <- selcol2(nofclust.height)

    # if (filename != ""){
    #     pdf(
    #         paste(
    #             filename,
    #             "pdf",
    #             sep = "."
    #         )
    #     )
    # }
    pdf("temp.pdf")

    if (showRowNames) {
        labRowVec <- row.names(m.df1)
    } else {
        labRowVec <- rep("", nrow(m.df1))
    }

    if (showColNames) {
        labColVec <- colnames(m.df1)
    } else {
        labColVec <- rep("", length(colnames(m.df1)))
    }

    if (plotSeparationLines) {
        colsep <- c(0:ncol(m.df1))
        rowsep <- c(0:nrow(m.df1))
    } else {
        colsep <- c(0, ncol(m.df1))
        rowsep <- c(0, nrow(m.df1))
    }

    hm <- heatmap.2(
        m.df1,
        trace = "none",
        dendrogram = "both",
        density.info = "none",
        keysize = 1,
        key = TRUE,
        Colv = Colv,
        hclust = hclustfunc, distfun = distfunc, col = hmcols,
        symbreak = T,
        labRow = labRowVec,
        labCol = labColVec,
        RowSideColors = clustcol.height[clusters],
        margins = c(10, 10),
        cexCol = 1,
        cexRow = 0.5,
        srtCol = 45,
        srtRow = 0,
        main = main,
        breaks = breaks,
        sepcolor = "black",
        sepwidth = c(5e-04, 5e-05),
        colsep = colsep,
        rowsep = rowsep
    )

    # if (filename != ""){
    #     dev.off()
    # }
    # dev.off()
    if (file.exists("temp.pdf")) {
        unlink("temp.pdf")
    }

    sorted <- m.df1[
        match(
            rev(
                labels(hm$rowDendrogram)
            ),
            rownames(m.df1)
        ),
    ]

    sorted <- sorted[, hm$colInd]
    # if (filename != ""){
    #     pdf(paste(filename, "colorkey.pdf", sep = "."))
    # }
    # plot.new()
    # par(lend = 1)
    # legend("topleft", legend = 1:nofclust.height, col = clustcol.height,
    #        lty = 1, lwd = 10)
    # if (filename != ""){
    #     dev.off()
    # }
    df.res <- list(sorted = sorted, clusters = clusters)
    return(df.res)
    # return(clusters)
}
##                                                                           ##
###############################################################################

###############################################################################
## (22) prepareDotPlotData()                                                 ##
###############################################################################

## This function is a derivative of the Seurat DotPlot function
#' @title DotPlotSB
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
DotPlotSB <- function(
  object,
  assay = NULL,
  features,
  cols = c("lightgrey", "blue"),
  col.min = -2.5,
  col.max = 2.5,
  dot.min = 0,
  dot.scale = 6,
  group.by = NULL,
  split.by = NULL,
  scale.by = "radius",
  scale.min = NA,
  scale.max = NA
) {
    assay <- assay %||% DefaultAssay(object = object)
    DefaultAssay(object = object) <- assay
    scale.func <- switch(
        EXPR = scale.by,
        size = scale_size,
        radius = scale_radius,
        stop("'scale.by' must be either 'size' or 'radius'")
    )

    data.features <- FetchData(
        object = object,
        vars = features
    )


    data.features$id <- if (is.null(x = group.by)) {
        Idents(object = object)
    } else {
        object[[group.by, drop = TRUE]]
    }

    if (!is.factor(x = data.features$id)) {
        data.features$id <- factor(x = data.features$id)
    }

    id.levels <- levels(x = data.features$id)

    data.features$id <- as.vector(x = data.features$id)

    if (!is.null(x = split.by)) {
        splits <- object[[split.by, drop = TRUE]]
        if (length(x = unique(x = splits)) > length(x = cols)) {
            stop("Not enought colors for the number of groups")
        }
        cols <- cols[1:length(x = unique(x = splits))]
        names(x = cols) <- unique(x = splits)
        data.features$id <- paste(data.features$id, splits, sep = "_")
        unique.splits <- unique(x = splits)
        id.levels <- paste0(
            rep(x = id.levels, each = length(x = unique.splits)),
            "_", rep(x = unique(x = splits), times = length(x = id.levels))
        )
    }

    PercentAbove <- function(x, threshold) {
        return(length(x = x[x > threshold]) / length(x = x))
    }

    data.plot <- lapply(
        X = unique(x = data.features$id),
        FUN = function(ident) {
            data.use <- data.features[data.features$id == ident, 1:(ncol(x = data.features) - 1), drop = FALSE]
            avg.exp <- apply(
                X = data.use,
                MARGIN = 2,
                FUN = function(x) {
                    return(mean(x = expm1(x = x)))
                }
            )

            pct.exp <- apply(
                X = data.use,
                MARGIN = 2,
                FUN = PercentAbove,
                threshold = 0
            )
            return(list(avg.exp = avg.exp, pct.exp = pct.exp))
        }
    )

    names(x = data.plot) <- unique(x = data.features$id)
    data.plot <- lapply(X = names(x = data.plot), FUN = function(x) {
        data.use <- as.data.frame(x = data.plot[[x]])
        data.use$features.plot <- rownames(x = data.use)
        data.use$id <- x
        return(data.use)
    })

    data.plot <- do.call(what = "rbind", args = data.plot)


    dfClust <- data.frame(data.plot %>% pivot_wider(!pct.exp, names_from = features.plot, values_from = avg.exp))
    row.names(dfClust) <- dfClust$id
    dfClust$id <- NULL

    if (ncol(dfClust) >= 2) {
        dfDist <- hclust(d = dist(t(dfClust)), method = "ward.D2")
        orderVec <- names(dfClust)[dfDist$order]
    } else {
        orderVec <- names(dfClust)
    }

    if (!is.null(x = id.levels)) {
        data.plot$id <- factor(x = data.plot$id, levels = id.levels)
    }

    avg.exp.scaled <- sapply(
        X = unique(x = data.plot$features.plot),
        FUN = function(x) {
            data.use <- data.plot[data.plot$features.plot == x, "avg.exp"]
            data.use <- scale(x = data.use)
            data.use <- MinMax(
                data = data.use,
                min = col.min,
                max = col.max
            )
            return(data.use)
        }
    )

    avg.exp.scaled <- as.vector(x = t(x = avg.exp.scaled))

    if (!is.null(x = split.by)) {
        avg.exp.scaled <- as.numeric(
            x = cut(
                x = avg.exp.scaled,
                breaks = 20
            )
        )
    }

    data.plot$avg.exp.scaled <- avg.exp.scaled
    data.plot$features.plot <- factor(
        x = data.plot$features.plot,
        levels = rev(x = features)
    )

    data.plot$pct.exp[data.plot$pct.exp < dot.min] <- NA
    data.plot$pct.exp <- data.plot$pct.exp * 100

    if (!is.null(x = split.by)) {
        splits.use <- vapply(
            X = strsplit(
                x = as.character(x = data.plot$id),
                split = "_"
            ), FUN = "[[", FUN.VALUE = character(length = 1L), 2
        )

        data.plot$colors <- mapply(FUN = function(color, value) {
            return(colorRampPalette(colors = c("grey", color))(20)[value])
        }, color = cols[splits.use], value = avg.exp.scaled)
    }
    color.by <- ifelse(
        test = is.null(x = split.by),
        yes = "avg.exp.scaled",
        no = "colors"
    )

    if (!is.na(x = scale.min)) {
        data.plot[data.plot$pct.exp < scale.min, "pct.exp"] <- scale.min
    }
    if (!is.na(x = scale.max)) {
        data.plot[data.plot$pct.exp > scale.max, "pct.exp"] <- scale.max
    }

    old <- theme_get()
    theme_set(theme_bw())

    data.plot$features.plot <- factor(data.plot$features.plot, levels = orderVec)
    if (is.factor(object@meta.data$clusterName)) {
        levels <- levels(object@meta.data$clusterName)
    } else {
        levels <- unique(object@meta.data$clusterName)
    }


    data.plot$id <- factor(data.plot$id, levels = levels)
    data.plot <- na.omit(data.plot)

    plot <- ggplot(
        data = data.plot, aes_string(x = "id", y = "features.plot")
    ) +
        theme(
            axis.text.y = element_text(size = 8),
            axis.text.x = element_text(size = 8, angle = 45, vjust = 1, hjust = 1),
            axis.title.y = element_blank(),
            axis.title.x = element_blank(),
            panel.border = element_rect(colour = "black", fill = NA, size = 1),
            plot.title = element_text(hjust = 0.5, size = 12),
            legend.position = "bottom"
        ) +
        geom_point(
            aes_string(size = "pct.exp", color = color.by)
            # ) + coord_fixed(
        ) +
        guides(size = guide_legend(title = "Perc Expr")) +
        labs(
            x = ifelse(test = is.null(x = split.by),
                yes = "Identity", no = "Split Identity"
            ),
            y = "Features"
        )

    if (nrow(data.plot) > 10) {
        plot <- plot + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1))
    }

    if (!is.null(x = split.by)) {
        plot <- plot + scale_color_identity()
    } else if (length(x = cols) == 1) {
        plot <- plot + scale_color_distiller(palette = cols)
    } else {
        plot <- plot + scale_color_gradient(low = cols[1], high = cols[2])
    }

    if (is.null(x = split.by)) {
        plot <- plot + guides(color = guide_colorbar(title = "Avg Expr"))
    }

    theme_set(old)

    return(plot)
}

# End of function

###############################################################################
## Hypergeometric test enrichment                                            ##

###############################################################################
## Method Determine row variability                                          ##
#' @title profileCluster
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "profileCluster",
    def = function( # Input gmt file with categories to test: dfGmt
                   # Output: table with enrichments
                   obj = "Obio",
                   markerList = "residualClusterMarkers",
                   gmtList = "clusterProfilerGMTList",
                   nTop = 10,
                   pvalueCutoff = 0.5) {
        library(clusterProfiler)
        library(ggplot2)
        library(tidyr)

        if (Obio@parameterList$geneIDcolumn != "mgi_symbol" & Obio@parameterList$geneIDcolumn != "hgnc_symbol") {
            queryGS <- "hgnc_symbol"
        } else {
            queryGS <- Obio@parameterList$geneIDcolumn
        }

        if (Obio@parameterList$host == "10.27.241.234") {
            urlString <- "biologic.thecrick.org"
        } else {
            urlString <- "biologic.crick.ac.uk"
        }

        VersionPdfExt <- paste0(".V", gsub("-", "", Sys.Date()), ".pdf")

        ## Set plotting colors ##
        plotNames <- sort(unique(names(gmtList)))

        library(scales)
        plotCols <- hue_pal()(length(plotNames))
        names(plotCols) <- plotNames

        catEnrichmentList <- list()

        ## markerList is derrived from a gmt file and has in the one position a category description.

        ## Determine colors ##
        library(scales)
        enrCols <- hue_pal()(length(gmtList))
        names(enrCols) <- names(gmtList)

        for (i in 1:length(markerList)) {
            geneVec <- markerList[[i]][2:length(markerList)]
            geneVec <- geneVec[geneVec != ""]
            geneVec <- geneVec[!is.na(geneVec)]
            first <- TRUE

            if (length(geneVec) > 0) {
                for (j in 1:length(gmtList)) {
                    egmt <- data.frame(
                        enricher(
                            geneVec,
                            TERM2GENE = gmtList[[j]],
                            pvalueCutoff = pvalueCutoff
                        )
                    )


                    if (!is.null(egmt)) {
                        if (nrow(egmt) > 0) {
                            egmt[["Collection"]] <- substr(names(gmtList)[j], 1, 10)
                        }
                        if (first) {
                            dfTempEnriched <- egmt
                            first <- FALSE
                        } else {
                            dfTempEnriched <- rbind(
                                dfTempEnriched,
                                egmt
                            )
                        }
                    }
                }
            }


            if (!first & nrow(dfTempEnriched > 0)) {
                dfTempEnriched <- dfTempEnriched[order(dfTempEnriched$p.adjust, decreasing = F), ]
                catEnrichmentList[[names(markerList)[i]]] <- dfTempEnriched
            }
            print(paste0(names(markerList)[i], " done."))
        }


        ## Make the plots ##
        plotList <- list()
        chnkVec <- as.vector(NULL, mode = "character")
        for (i in 1:length(catEnrichmentList)) {
            catName <- names(catEnrichmentList)[i]
            catNameString <- gsub("__", "_", names(catEnrichmentList)[i])

            dfEnr <- catEnrichmentList[[i]]
            dfEnr[["lg10p"]] <- -1 * log10(dfEnr$p.adjust)
            dfEnr <- unique(dfEnr[, c("ID", "lg10p", "Collection")])
            dfEnr[["Cluster"]] <- catNameString

            dfEnr <- dfEnr[order(dfEnr$lg10p, decreasing = T), ]

            if (i == 1) {
                dfResTable <- dfEnr
            } else {
                dfResTable <- rbind(
                    dfResTable,
                    dfEnr
                )
            }

            if (nTop > nrow(dfEnr)) {
                tempSel <- nrow(dfEnr)
            } else {
                tempSel <- nTop
            }
            dfEnr <- dfEnr[1:tempSel, ]
            dfEnr <- dfEnr[order(dfEnr$lg10p, decreasing = F), ]
            dfEnr$ID <- substr(dfEnr$ID, 1, 40)
            dfEnr$ID <- factor(dfEnr$ID, levels = unique(dfEnr$ID))
            tag <- paste0("Cell_Types_", names(catEnrichmentList)[i])

            tempPlotCols <- plotCols[unique(dfEnr$Collection)]

            plotList[[tag]] <- ggplot(
                data = dfEnr, aes(x = ID, y = lg10p, fill = Collection)
            ) +
                geom_hline(yintercept = c(-1 * log10(0.05)), color = "black", size = 0.5, lty = 2) +
                geom_bar(stat = "identity", colour = "black") +
                coord_flip() +
                scale_fill_manual("CatType", values = enrCols) +
                theme(
                    axis.text.y = element_text(size = 8),
                    axis.text.x = element_text(size = 8),
                    axis.title.y = element_text(size = 8),
                    axis.title.x = element_text(size = 8),
                    axis.line = element_line(colour = "black"),
                    panel.border = element_rect(colour = "black", fill = NA, size = 1),
                    plot.title = element_text(hjust = 0.5, size = 12)
                ) +
                labs(title = paste0(gsub("__", "_", tag), " enriched genes"), y = "-log10(padj)", x = "") +
                geom_hline(yintercept = 0, color = "black", size = 0.5) +
                theme_bw()


            ## Save to file ##
            FNbase <- paste0("CellTypeEnrichment_", tag, VersionPdfExt)
            FN <- paste0(obj@parameterList$reportFigDir, FNbase)
            FNrel <- paste0("report_figures/", FNbase)


            pdf(FN)
            print(plotList[[tag]])
            dev.off()

            link <- paste0(
                '<a href="https://', urlString, "/",
                obj@parameterList$project_id,
                '/category-view?category_type=Cell Type Signatures" target="_blank">CategoryView > Cell Signatures</a>'
            )

            ## Create R markdown chunk ##
            figLegend <- paste0(
                "**Figure ",
                figureCount,
                "**: Enrichment analysis of cluster gene signatures to infer the cluster cell type. ",
                'Download a pdf of this figure <a href="', FNrel, '" target="_blank">here</a>. To view these gene sets in the context of your data, go to ', link, " and find these categories using the search box."
            )
            figureCount <- figureCount + 1

            NewChnk <- paste0(
                "#### ", gsub("__", "_", tag),
                "\n```{r enrichr_", tag, ", results='asis', echo=F, eval=TRUE, warning=FALSE, fig.cap='",
                figLegend, "'}\n",
                "\n",
                "\n print(plotList[['", tag, "']])",
                "\n cat(  '\n')",
                "\n\n\n```\n"
            )
            chnkVec <- c(
                chnkVec,
                NewChnk
            )
        }

        returnList <- list(
            "chnkVec" = chnkVec,
            "plotList" = plotList,
            "dfResTable" = dfResTable
        )
        return(returnList)
    }
)
