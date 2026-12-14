## Done creating dds base object and norm counts table                       ##
###############################################################################

#' Create PCA-loading fit plots for each fitted principal component
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part B (DESeq2 PCA
#' module), called at the end of [doLinearFittings()]: for each principal
#' component fitted there, builds a ggplot scatter of the per-gene fit
#' estimate against `-log10(padj)`, with point size and transparency given by
#' the fit `r2`, and stores it in `obj@plotCollection`.
#'
#' @param obj A [bioLOGIC-class] object with `obj@dfPCAgenes` (from
#'   [doLinearFittings()]), `obj@dfGeneAnnotation` and
#'   `obj@parameterList$primaryAlignmentGeneID` / `geneIDcolumn` set.
#' @return The input `bioLOGIC` object with one `ggplot` object added to
#'   `obj@plotCollection` per fitted component, named `"<dim>_PCA_fitting"`
#'   (e.g. `"PCA1_PCA_fitting"`). Plots whose construction raises an error,
#'   warning or message are silently not added.
#' @details
#' * Components `<dim>` are taken from columns named
#'   `contrast_P_lg10p_<dim>` in `obj@dfPCAgenes`.
#' * For each `<dim>`, the gene symbol column and all columns ending in `<dim>`
#'   are selected and `<dim>` is replaced by `PCA` in their names; columns
#'   `contrast_P_PCA_estimatePCA`, `contrast_P_lg10p_PCA` and `r2_PCA` must
#'   result (as produced by [doLinearFittings()]).
#' * `dfPCAgenes` is merged (`all = TRUE`) with the unique gene ID / symbol
#'   pairs of `dfGeneAnnotation`; all `NA` become `""` and missing symbols
#'   are replaced by the gene ID. Rows are ordered by decreasing `r2_PCA`.
#' @section Side effects:
#'   Attaches ggplot2 with `library(ggplot2)`. No files are written.
#' @note If `obj@dfPCAgenes` has no `contrast_P_lg10p_` column the loop runs
#'   once with `NA` and no useful plot is produced. Numeric columns containing
#'   `NA` become character after the `NA` -> `""` replacement.
#' @examples
#' \dontrun{
#' # normally called inside doLinearFittings()
#' Obio <- createPCAloadingPlots(Obio)
#' names(Obio@plotCollection)
#' }
#' @seealso [doLinearFittings()], [doPCA()]
#' @family plotting functions
#' @export
setGeneric(
    name = "createPCAloadingPlots",
    def = function(obj) {
        library(ggplot2)
        ## One plot per fitted dimension, detected via contrast_P_lg10p_<dim> columns ##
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
        ## Genes without a symbol are labelled with their gene ID ##
        dfPlot[is.na(dfPlot)] <- ""
        dfPlot[dfPlot[, obj@parameterList$geneIDcolumn] == "", obj@parameterList$geneIDcolumn] <- dfPlot[dfPlot[, obj@parameterList$geneIDcolumn] == "", obj@parameterList$primaryAlignmentGeneID]

        for (i in 1:length(plotTask)) {
            plotName <- paste0(plotTask[i], "_PCA_fitting")
            cols <- c(obj@parameterList$geneIDcolumn, names(dfPlot)[grep(paste0(plotTask[i], "$"), names(dfPlot))])
            dfPlotSel <- unique(dfPlot[, cols])
            ## e.g. r2_PCA1 -> r2_PCA so the aes() below is dimension-independent ##
            names(dfPlotSel) <- gsub(plotTask[i], "PCA", names(dfPlotSel))
            dfPlotSel <- dfPlotSel[order(dfPlotSel$r2_PCA, decreasing = TRUE), ]


            ## Any error, warning or message aborts the assignment: the plot is then
            ## silently missing from plotCollection.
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
#' Cluster samples on the most variable genes (plot output disabled)
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part B (DESeq2 PCA
#' module, call commented out in `B.6.DEseq2.PCA.Rmd`): transforms the DESeq2
#' counts, selects the most variable genes and clusters the samples
#' hierarchically. The code that stored the dendrogram plot is commented out,
#' so the clustering result is discarded.
#'
#' @param obj A [bioLOGIC-class] object with `obj@ObjDds` (a `DESeqDataSet`,
#'   see [createDdsObject()]) and `obj@dfDesign$sample.id`.
#' @param Ntop4pca Integer. Number of most variable genes (by row variance of
#'   the transformed counts) used for clustering. Default `500`.
#' @param plotname Character. Intended `plotCollection` name of the dendrogram.
#'   Not used, because plotting is disabled. Default `"dendrogram"`.
#' @return The input `bioLOGIC` object, unchanged.
#' @details
#' * Transformation: [DESeq2::varianceStabilizingTransformation()] if the
#'   design has more than 50 unique `sample.id`s, otherwise [DESeq2::rlog()].
#' * Top `Ntop4pca` genes by `rowVars(assay(rld))`; distance
#'   `1 - Pearson correlation` between samples; [stats::hclust()] with
#'   `method = "ward.D"`.
#' @section Side effects:
#'   The rlog/VST transformation is computed once per `ObjDds` and reused by
#'   [addCoVar()], [doPCA()], [doLinearFittings()] and [createSampleDendrogram()].
#'   Attaches ggdendro with `library(ggdendro)`. `rowVars()` and `assay()` are
#'   not imported by the package and are looked up on the search path, so a
#'   package providing them (e.g. SummarizedExperiment and matrixStats or
#'   genefilter) must be attached. No files are written.
#' @note The function only consumes time (rlog can take minutes on large
#'   designs); it returns `obj` unchanged.
#' @examples
#' \dontrun{
#' # B.6.DEseq2.PCA.Rmd (currently commented out in the template)
#' Obio <- createSampleDendrogram(
#'     obj = Obio,
#'     Ntop4pca = Obio@parameterList$NtopGenes,
#'     plotname = "dendrogram10000"
#' )
#' }
#' @seealso [createDdsObject()], [doPCA()]
#' @family plotting functions
#' @export
setGeneric(
    name = "createSampleDendrogram",
    def = function(obj,
                   Ntop4pca = 500,
                   plotname = "dendrogram") {
        library(ggdendro)
        ###########################################################################
        ## Create dendrogram                                                     ##

        ## vst for > 50 samples, rlog otherwise (rlog is slow on large designs) ##
        if (length(unique(obj@dfDesign$sample.id)) > 50) {
            rld <- .bstTransform(obj@ObjDds, "vst")
        } else {
            rld <- .bstTransform(obj@ObjDds, "rlog")
        }

        rv <- rowVars(assay(rld))
        select <- order(rv, decreasing = TRUE)[seq_len(Ntop4pca)]

        normCounts <- (assay(rld)[select, ])

        ## 1 - Pearson correlation distance, Ward clustering; hr is not stored
        ## because the plotting code below is disabled.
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
#' Flag genes that pass a fold-change (and optional p-value) cut-off
#'
#' @description
#' Part B helper (LRT/DGE heatmap module, call commented out in
#' `B.7.DEseq2.LRT.DGE.Rmd`): adds or overwrites a 0/1 column that marks rows
#' of a results table where at least one selected column exceeds an absolute
#' cut-off (optionally combined with a p-value cut-off). The flag is used to
#' pick genes for heatmaps.
#'
#' @param dfData A `data.frame` of per-gene results (e.g. `df.summary`). The
#'   default `"df.summary"` is a placeholder string that must be replaced by
#'   the data frame itself; with the default the function fails.
#' @param selCol Character. Regular expression selecting the value columns
#'   (via [grep()] on the column names). Default `"logFC"`.
#' @param cutOff Numeric. Absolute cut-off: a value counts if
#'   `> cutOff` or `< -cutOff`. Default `0.75`.
#' @param pSelCol Character. Regular expression selecting the p-value
#'   columns. Only used if `pCutOff != 1`. Default `"padj"`.
#' @param pCutOff Numeric. P-value cut-off (`<`). The value `1` (default)
#'   disables the p-value condition.
#' @param zeroOneCol Character. Name of the flag column to create. It is
#'   excluded from the `selCol` matches. Default `"logFC_cut_off"`.
#' @param geneID Character. Gene symbol column used to count the selected
#'   genes. Default `"hgnc_symbol"`.
#' @return `dfData` with column `zeroOneCol` set to numeric `1` for rows
#'   passing the criterion in at least one selected column and `0` otherwise.
#'   All other columns are unchanged.
#' @details
#' * `cols` = names matching `selCol` minus those matching `zeroOneCol`;
#'   `pCols` = names matching `pSelCol`.
#' * With `pCutOff != 1`, `cols[i]` is paired with `pCols[i]` by position, so
#'   both must list the contrasts in the same order.
#' * The number of unique (flag, `geneID`) pairs with flag 1 is printed.
#' @section Side effects:
#'   Prints `"<n> genes selected."`.
#' @note `NA` values in a selected column make the function fail
#'   (`NA` subscript in a data frame assignment). If no column matches
#'   `selCol` the function fails.
#' @examples
#' \dontrun{
#' # B.7.DEseq2.LRT.DGE.Rmd (currently commented out in the template)
#' df.summary <- selectHeatmapGenes(
#'     dfData = df.summary,
#'     cutOff = 1.3,
#'     zeroOneCol = "logFC_cut_off",
#'     selCol = "contrast_1_lg10p",
#'     geneID = Obio@parameterList$geneIDcolumn
#' )
#' }
#' @seealso [make.hm()]
#' @family plotting functions
#' @export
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

    ## The flag column itself may match selCol: exclude it ##
    pos <- grep(zeroOneCol, cols)
    if (length(pos) > 0) {
        cols <- cols[-pos]
    }

    ## Count, per row, the columns passing the cut-off; with a p-value cut-off
    ## pCols[i] is paired with cols[i] by position.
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

    ## Collapse counts to a 0/1 flag ##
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
#' Cluster a numeric matrix with heatmap.2 and return the sorted matrix
#'
#' @description
#' Helper used by [datatable.to.website.ptm()] (website / heatmap preparation):
#' hierarchically clusters the rows (and optionally columns) of a matrix with
#' [gplots::heatmap.2()], cuts the row tree into `k.number` clusters and
#' returns the matrix in dendrogram order together with the cluster
#' assignment. The heatmap itself is drawn on a throw-away pdf device and is
#' not kept.
#'
#' @param m.df1 Numeric matrix with row names (genes) and column names
#'   (samples/conditions), e.g. row-centred log2 values.
#' @param filename Character. Not used (file output is commented out).
#'   Default `"heatmap"`.
#' @param k.number Integer. Number of row clusters for [stats::cutree()];
#'   must not exceed `nrow(m.df1)`. Default `10`.
#' @param n.colors Integer. Number of colour breaks, spanning
#'   `-max(abs(m.df1))` to `max(abs(m.df1))`. Default `1000`.
#' @param hclust.method Character. Agglomeration method for [stats::hclust()].
#'   Default `"complete"`.
#' @param dist.method Character. Distance method for [stats::dist()]. Default
#'   `"euclidean"`.
#' @param main Character. Heatmap title. Default `""`.
#' @param Colv Logical (or dendrogram). Passed to `heatmap.2()`: cluster
#'   columns (`TRUE`, default) or keep their order (`FALSE`).
#' @param showRowNames Logical. Show row labels. Default `FALSE`.
#' @param showColNames Logical. Show column labels. Default `TRUE`.
#' @param plotSeparationLines Logical. Draw separation lines between all
#'   cells (`TRUE`) or only at the outer border (`FALSE`, default).
#' @return A `list` with
#'   * `sorted`: `m.df1` with rows in displayed dendrogram order (top to
#'     bottom) and columns in `heatmap.2` column order (`hm$colInd`);
#'   * `clusters`: named integer vector from [stats::cutree()] (names = row
#'     names, in the original row order of `m.df1`).
#' @details
#' * Row distance [stats::dist()] with `dist.method`, clustering
#'   [stats::hclust()] with `hclust.method`; the same functions are passed to
#'   `heatmap.2()` (rows are therefore clustered twice).
#' * Colours: ramp `#3060cf` - `#fffbbc` - `#c4463a`; row side colours from
#'   `RColorBrewer` `Set1` per cluster.
#' @section Side effects:
#'   Attaches RColorBrewer and gplots with `library()`. Opens a pdf device on
#'   `temp.pdf` in the current working directory and deletes that file
#'   (including any pre-existing `temp.pdf`) after plotting; the device is
#'   **not closed** and stays the active graphics device.
#' @note Each call leaves one open pdf device; R allows at most 63 open
#'   devices.
#' @examples
#' \dontrun{
#' # as used in datatable.to.website.ptm()
#' hm.res <- make.hm(
#'     m.cluster,
#'     filename = "",
#'     k.number = 10,
#'     n.colors = 20,
#'     hclust.method = "ward.D2",
#'     dist.method = "euclidean",
#'     main = "",
#'     Colv = FALSE
#' )
#' head(hm.res$sorted)
#' table(hm.res$clusters)
#' }
#' @seealso [selectHeatmapGenes()], [datatable.to.website.ptm()]
#' @family plotting functions
#' @export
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

    ## Cluster membership in the original row order of m.df1 ##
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
    ## heatmap.2 is drawn on a throw-away pdf device in the working directory;
    ## this device is never closed (see dev.off() commented out below).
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

    ## Rows in displayed order (top to bottom), columns as clustered ##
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
#' Seurat-style dot plot with clustered feature order
#'
#' @description
#' Single-cell helper derived from `Seurat::DotPlot()`: for each identity
#' class, computes the mean expression (`mean(expm1(x))`) and the fraction of
#' cells with expression > 0 of each feature and draws a dot plot. Unlike the
#' Seurat version, features are ordered by Ward clustering of their average
#' expression and identities are ordered by `object@meta.data$clusterName`.
#'
#' **Seurat must be loaded** (`library(Seurat)`, together with ggplot2, tidyr
#' and magrittr) before calling this function: it uses Seurat functions that
#' the package does not import.
#'
#' @param object A Seurat object; `object@meta.data` must contain a
#'   `clusterName` column whose values match the identity classes.
#' @param assay Character or `NULL`. Assay to use; `NULL` (default) uses
#'   `DefaultAssay(object)`.
#' @param features Character vector of features (genes) passed to
#'   `FetchData()`. No default.
#' @param cols Character vector of colours. Two colours give a
#'   `low`/`high` gradient; one is used as a `scale_color_distiller` palette;
#'   with `split.by`, one colour per split level. Default
#'   `c("lightgrey", "blue")`.
#' @param col.min Numeric. Lower clip for the scaled average expression.
#'   Default `-2.5`.
#' @param col.max Numeric. Upper clip for the scaled average expression.
#'   Default `2.5`.
#' @param dot.min Numeric. Fractions below this value are set to `NA`; those
#'   rows are then removed. Default `0`.
#' @param dot.scale Numeric. Not used by the implementation. Default `6`.
#' @param group.by Character or `NULL`. Meta data column defining the
#'   identities; `NULL` (default) uses `Idents(object)`.
#' @param split.by Character or `NULL`. Meta data column to split identities
#'   by. Default `NULL`.
#' @param scale.by Character. `"radius"` (default) or `"size"`; only
#'   validated (any other value stops), the chosen scale is not applied.
#' @param scale.min Numeric. Lower limit of the percentage expressed; smaller
#'   values are raised to it. Default `NA` (no limit).
#' @param scale.max Numeric. Upper limit of the percentage expressed. Default
#'   `NA` (no limit).
#' @return A `ggplot` object with x = identity, y = feature, point size =
#'   percentage expressed (`pct.exp`), colour = scaled average expression
#'   (`avg.exp.scaled`) or per-split colours. Underlying data columns:
#'   `avg.exp`, `pct.exp`, `features.plot`, `id`, `avg.exp.scaled`
#'   (and `colors` with `split.by`).
#' @details
#' * Average expression per identity is z-scaled per feature across
#'   identities and clipped to `col.min`..`col.max` (Seurat `MinMax()`).
#' * Feature order: [stats::hclust()] (`ward.D2`) of the identity x feature
#'   matrix of average expression, if there are at least two features.
#' * Identity order: levels of `object@meta.data$clusterName` (or its unique
#'   values). Rows whose identity or feature does not match these orders are
#'   removed by [stats::na.omit()].
#' * x labels are rotated by 90 degrees when there are more than 10
#'   identity-feature pairs.
#' @section Required packages:
#'   Attach these packages before calling `DotPlotSB()`:
#'   ```
#'   library(Seurat)    # DefaultAssay(), DefaultAssay<-, FetchData(), Idents(), MinMax()
#'   library(ggplot2)   # ggplot(), geom_point(), scales, themes
#'   library(tidyr)     # pivot_wider()
#'   library(magrittr)  # %>%
#'   ```
#'   They are not imported by biologicSeqTools2. Without Seurat attached the
#'   function stops at its first step with
#'   `could not find function "DefaultAssay<-"`.
#' @section Side effects:
#'   Temporarily sets the global ggplot theme to `theme_bw()` and restores the
#'   previous theme before returning.
#' @note Requires Seurat to be loaded (see Required packages). Feature names are made syntactic by [data.frame()] before
#'   clustering (e.g. `HLA-DRA` -> `HLA.DRA`); such features do not match the
#'   clustered order and are dropped from the plot. With `split.by` the
#'   identities `<id>_<split>` do not match `clusterName` and all rows are
#'   dropped.
#' @examples
#' \dontrun{
#' library(Seurat)
#' library(ggplot2)
#' library(tidyr)
#' library(magrittr)
#' p <- DotPlotSB(
#'     object = OsC,
#'     features = c("Cd3e", "Cd19", "Lyz2"),
#'     group.by = "clusterName"
#' )
#' print(p)
#' }
#' @seealso [profileCluster()]
#' @family plotting functions
#' @export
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


    ## Order features by Ward clustering of average expression; data.frame()
    ## makes the feature names syntactic (e.g. "-" -> ".").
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

    ## Temporarily set theme_bw() as default theme; restored before returning ##
    old <- theme_get()
    theme_set(theme_bw())

    data.plot$features.plot <- factor(data.plot$features.plot, levels = orderVec)
    ## Identity order comes from meta.data$clusterName; identities or features
    ## not found in these orders become NA and are removed by na.omit() below.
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
#' Gene set enrichment of cluster marker lists with plots and Rmd chunks
#'
#' @description
#' S4 generic (the implementation is held in `def`). Single-cell reporting
#' helper: runs [clusterProfiler::enricher()] for each cluster marker gene
#' list against each supplied TERM2GENE gene set collection, saves a bar plot
#' of the top enriched categories per cluster as pdf and returns the plots,
#' a combined results table and R Markdown chunks for the report.
#'
#' @param obj A [bioLOGIC-class] object; `obj@parameterList$reportFigDir` and
#'   `project_id` are used. The default `"Obio"` is a placeholder string that
#'   must be replaced by the object.
#' @param markerList Named list, one element per cluster: a character vector
#'   whose first element is a description and whose remaining elements are
#'   gene symbols (gmt-like). The default `"residualClusterMarkers"` is a
#'   placeholder string that must be replaced.
#' @param gmtList Named list of TERM2GENE data frames (columns term, gene) for
#'   `enricher()`; names are the collection names. The default
#'   `"clusterProfilerGMTList"` is a placeholder string that must be replaced.
#' @param nTop Integer. Maximum number of categories shown per cluster plot.
#'   Default `10`.
#' @param pvalueCutoff Numeric. `pvalueCutoff` passed to `enricher()`.
#'   Default `0.5`.
#' @return A `list` with
#'   * `chnkVec`: character vector, one R Markdown chunk per plotted cluster
#'     (header, figure legend with a pdf link and a CategoryView link);
#'   * `plotList`: named list of `ggplot` bar plots, names
#'     `"Cell_Types_<cluster>"`;
#'   * `dfResTable`: `data.frame` with columns `ID`, `lg10p` (= -log10
#'     `p.adjust`), `Collection` (first 10 characters of the gmtList name) and
#'     `Cluster`, for all enriched categories of all clusters.
#' @details
#' * Per cluster, enricher results of all collections are row-bound and
#'   ordered by `p.adjust`; clusters without results are skipped.
#' * Plot: top `nTop` categories by `lg10p` (IDs truncated to 40 characters),
#'   dashed line at `-log10(0.05)`.
#' * The web link host is `biologic.thecrick.org` if
#'   `Obio@parameterList$host == "10.27.241.234"`, else
#'   `biologic.crick.ac.uk`.
#' @section Side effects:
#'   Attaches clusterProfiler, ggplot2, tidyr and scales with `library()`.
#'   Reads the **global variables** `Obio` (for `geneIDcolumn` and `host`,
#'   instead of `obj`) and `figureCount` (starting figure number). Writes one
#'   pdf per cluster to
#'   `<reportFigDir>CellTypeEnrichment_Cell_Types_<cluster>.V<YYYYMMDD>.pdf`.
#'   Prints `"<cluster> done."` per cluster.
#' @note Gene vectors are taken as `markerList[[i]][2:length(markerList)]`,
#'   i.e. truncated or extended to the number of clusters rather than the
#'   length of each marker vector. Fails if no cluster has enriched
#'   categories or if the first cluster has no genes.
#' @examples
#' \dontrun{
#' figureCount <- 1
#' res <- profileCluster(
#'     obj = Obio,
#'     markerList = residualClusterMarkers,
#'     gmtList = clusterProfilerGMTList,
#'     nTop = 10,
#'     pvalueCutoff = 0.5
#' )
#' cat(res$chnkVec)
#' }
#' @seealso [DotPlotSB()], [clusterProfiler::enricher()]
#' @family plotting functions
#' @export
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

        ## NOTE: reads the global variable Obio, not the argument obj ##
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
            ## Element 1 is the description. NOTE: the upper index uses
            ## length(markerList), not length(markerList[[i]]).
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
            ## figureCount is read from the global environment on first use ##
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
