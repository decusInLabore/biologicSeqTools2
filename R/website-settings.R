## End make heatmap                                                          ##
###############################################################################

###############################################################################
## (1) Datatable.to.website.ptm                                              ##
###############################################################################

# df data input
# Requires a logFC mention in the contrast_X_

#' Prepare a results table for the bioLOGIC website (heatmap clustering and PTM columns)
#'
#' @description
#' Legacy website helper (Part C, website upload). Takes the per-gene results
#' table, filters low-count rows, ranks rows by coefficient of variation,
#' builds log2 heatmap columns (`lg2_avg_*`), clusters them with [make.hm()]
#' and adds cluster order/ID columns. For phospho/PTM tables (column
#' `p_site_env`) it also adds one column per sequence-window position.
#'
#' @param df.data data.frame. Results table with one row per feature. Must
#'   contain `gene.id.column`, the columns matched by `selector4heatmap.cols`
#'   and, for the coefficient of variation, `norm_counts_*` columns. Optional
#'   columns `count_cut_off`, `logFC_cut_off` and `p_site_env` are used if
#'   present.
#' @param gene.id.column Character. Name of the gene identifier column; rows
#'   with `NA` in it are dropped. Default `"ENSMUSG"`.
#' @param heatmap.genes Character vector of IDs (same ID type as
#'   `gene.id.column`) to restrict the heatmap to. Default `""` = all genes
#'   (after `logFC_cut_off` filtering), capped at `n.cluster.genes`.
#' @param n.cluster.genes Integer. Maximum number of genes clustered; if more
#'   are selected, the genes with the highest coefficient of variation are
#'   kept. Default 6000.
#' @param count.data Logical. If `TRUE` and no `count_cut_off` column exists,
#'   it is computed as the mean of all `norm_counts` columns; if `FALSE`
#'   (default) it is set to 5 for every row.
#' @param logFC.cut.off Numeric (0 or 1). Not used by the code; the
#'   `logFC_cut_off` *column* of `df.data` controls heatmap row selection.
#'   Default 0.
#' @param selector4heatmap.cols Character. Regular expression selecting the
#'   columns used for the heatmap (e.g. `"logFC"` or `"norm_counts_"`).
#'   Default `"logFC"`.
#' @param heatmap.preprocessing Character. `"lg2"` (log2 of the values),
#'   `"lg2.row.avg"` (default; log2 of value / row mean of non-zero values) or
#'   anything else (e.g. `"none"`) to use values as they are.
#' @param hm.cut.off Numeric. Heatmap values are capped to
#'   `[-hm.cut.off, hm.cut.off]`. Default 4.
#' @param n.hm.cluster Integer. Number of row clusters (`k` in
#'   `cutree()`). Default 10.
#' @param count.cut.off.filter Numeric. Rows with `count_cut_off` less than or
#'   equal to this value are removed. Default 1.
#'
#' @return A data.frame (row order follows `merge()` on `row_id`) containing
#'   the input columns plus:
#'   * `count_cut_off` (if it was absent), `row_id` (`"R1"`, `"R2"`, ...),
#'     `CoVar` (sd/mean of `norm_counts_*`, 0 for rows with
#'     `count_cut_off <= 1`), `CoVarOrder` (rank by decreasing `CoVar`);
#'   * `lg2_avg_<sample>` heatmap values (pre-processed and capped), with
#'     `lg2_avg_*` and `norm_counts_*` columns re-ordered to the clustered
#'     sample order where possible;
#'   * `logFC_cut_off` (0 if it was absent), `cluster_order` (row position in
#'     the clustered heatmap, 0 if not shown) and `cluster_id` (row cluster,
#'     0 if not shown);
#'   * for PTM tables: `p_site_env` trimmed to 15 residues with only the
#'     central residue upper-case, and `ppos_minus_7` ... `ppos_plus_7`;
#'   * `row_names` (`1:nrow`).
#'
#'   `NA` values are replaced by `""` (which turns affected columns into
#'   character) and `.`/space in column names are replaced by `_`.
#' @details
#' * Rows are de-duplicated and filtered by `count_cut_off`.
#' * Heatmap column names are derived from the selected columns by removing
#'   `contrast_` plus the contrast number, or `norm_counts_`, then prefixing
#'   `lg2_avg_`.
#' * `Inf`/`-Inf` heatmap values are set to 0 before capping.
#' * [make.hm()] is called twice (`Colv = FALSE`, then `Colv = TRUE`); only
#'   the second, column-clustered result (`$sorted`, `$clusters`) is used.
#' @section Side effects:
#'   No files are kept. Each [make.hm()] call writes and deletes `temp.pdf` in
#'   the current working directory, opens a PDF graphics device that is not
#'   closed, and attaches `RColorBrewer` and `gplots` with `library()`.
#' @note `logFC.cut.off` is ignored. If `df.data` contains `NA` in numeric
#'   columns they become character, which can make `rowSums()` fail when
#'   `count.data = TRUE`.
#' @examples
#' \dontrun{
#' dfWeb <- datatable.to.website.ptm(
#'     df.data = dfData,
#'     gene.id.column = "mgi_symbol",
#'     selector4heatmap.cols = "norm_counts_",
#'     heatmap.preprocessing = "lg2.row.avg",
#'     hm.cut.off = 4,
#'     n.hm.cluster = 10
#' )
#' }
#' @seealso [make.hm()], [create.website.parameters()], [createSettingsFile()]
#' @family website settings functions
#' @export
datatable.to.website.ptm <- function(
  df.data,
  gene.id.column = "ENSMUSG",
  heatmap.genes = "", # Relevant genes has to be the same id class as in gene.id.column
  n.cluster.genes = 6000,
  count.data = FALSE,
  logFC.cut.off = 0, # Either 0 or 1. If 1, then df.data needs to contain
  # a logFC_cut_off column that is either 0 (exclude row in heatmap)
  # or 1 (include row in heatmap)
  selector4heatmap.cols = "logFC",
  heatmap.preprocessing = "lg2.row.avg", # possible: "lg2", "lg2.row.avg", "none"
  hm.cut.off = 4,
  n.hm.cluster = 10,
  count.cut.off.filter = 1
) {
    ###########################################################################
    ## Prepare data table                                                    ##

    # Remove all rows not featuring as an entry in the primary.gene.id.column
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data <- unique(df.data)
    ## NOTE: writing "" into NA cells coerces the affected numeric columns to character
    df.data[is.na(df.data)] <- ""

    # Enable filtering of low count rows

    ## count_cut_off = mean of the norm_counts columns (count.data = TRUE) or a constant 5, i.e. no low-count filtering
    if (length(grep("^count_cut_off$", names(df.data))) == 0) {
        if (count.data) {
            df.data[["count_cut_off"]] <- 0
            df.data[, "count_cut_off"] <- rowSums(df.data[, grep("norm_counts", names(df.data))])
            df.data[, "count_cut_off"] <- df.data[, "count_cut_off"] / length(grep("norm_counts", names(df.data)))
        } else {
            df.data[["count_cut_off"]] <- 5
        }
    }


    df.data <- df.data[df.data$count_cut_off > count.cut.off.filter, ]

    df.data[["row_id"]] <- paste(
        rep("R", nrow(df.data)),
        1:nrow(df.data),
        sep = ""
    )

    ## Calculate coeficient of variation based on norm_counts column for each row
    df.data["CoVar"] <- 0

    ## Ignore low-intesity rows ##
    df.data[df.data$count_cut_off > 1, "CoVar"] <- apply(
        df.data[df.data$count_cut_off > 1, grep("^norm_counts_", names(df.data))],
        1,
        function(x) sd(x) / mean(x)
    )

    df.data[is.na(df.data)] <- 0
    ## Rows with mean 0 give CoVar = Inf; cap them at the largest finite CoVar
    df.data[df.data$CoVar == Inf, "CoVar"] <- max(df.data[df.data$CoVar < Inf, "CoVar"])


    # Order from highest to lowest CoVar
    df.data <- df.data[order(df.data$CoVar, decreasing = TRUE), ]
    df.data[["CoVarOrder"]] <- 1:nrow(df.data)

    # Select columns for heatmaps and plot display

    df.lg2.row.avg.table <- df.data[, grep(selector4heatmap.cols, names(df.data))]

    row.names(df.lg2.row.avg.table) <- df.data[, "row_id"]

    ## Remove column handle from heatmap column ##
    if (length(grep("contrast_", names(df.lg2.row.avg.table))) > 0) {
        names(df.lg2.row.avg.table) <- gsub("contrast_", "", names(df.lg2.row.avg.table))

        ## Remove contrast number ##
        ## Drop the single-character contrast number left after removing "contrast_"
        names(df.lg2.row.avg.table) <- substr(
            names(df.lg2.row.avg.table),
            2,
            100
        )
    } else if (length(grep("norm_counts_", names(df.lg2.row.avg.table))) > 0) {
        names(df.lg2.row.avg.table) <- gsub(
            "norm_counts_",
            "",
            names(df.lg2.row.avg.table)
        )
    }

    ## Take care of double digit contrast numbers ##
    names(df.lg2.row.avg.table) <- gsub(
        "^_",
        "",
        names(df.lg2.row.avg.table)
    )

    names(df.lg2.row.avg.table) <- paste(
        "lg2_avg_",
        names(df.lg2.row.avg.table),
        sep = ""
    )

    # Ensure numericness
    ## apply() returns a matrix; columns may have become character above
    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))] <- apply(
        df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))],
        2,
        as.numeric
    )

    ## End df.lg2.row.avg.table creation for all rows                        ##

    ###########################################################################
    ## Create heatmap parameters and default selections                      ##

    # Data preprocessing accoring to selection #
    ## The row-wise loops below are kept only for a table without rows (where
    ## 1:nrow() iterates over 1 and 0); otherwise the same arithmetic runs on whole
    ## columns. This gives bit-identical values: the same mean() of the same non-zero
    ## values per row, and the same element-wise division and log2().
    if (nrow(df.lg2.row.avg.table) > 0 && heatmap.preprocessing %in% c("lg2", "lg2.row.avg")) {
        if (heatmap.preprocessing == "lg2") {
            df.lg2.row.avg.table[] <- lapply(df.lg2.row.avg.table, log2)
        } else {
            ## Row means of the non-zero lg2_avg values (0 if a row has none)
            mRows <- as.matrix(df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))])
            row_means <- rep(0, nrow(df.lg2.row.avg.table))
            for (i in seq_len(nrow(mRows))) {
                temp.row <- mRows[i, ]
                temp.row <- temp.row[temp.row != 0]
                if (length(temp.row) > 0) {
                    row_means[i] <- mean(temp.row)
                }
            }
            # Avoid devison by 0
            row_means[row_means == 0] <- 0.001
            df.lg2.row.avg.table[] <- lapply(df.lg2.row.avg.table, function(x) log2(x / row_means))
        }
    } else if (heatmap.preprocessing == "lg2") {
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ])
        }
    } else if (heatmap.preprocessing == "lg2.row.avg") {
        # Calculate row means
        row_means <- rep(0, nrow(df.lg2.row.avg.table))

        ## Row mean over non-zero values only (zeros are treated as missing)
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            temp.row <- df.lg2.row.avg.table[i, grep("lg2_avg", names(df.lg2.row.avg.table))]
            temp.row <- temp.row[temp.row != 0]
            if (length(temp.row) > 0) {
                row_means[i] <- mean(temp.row)
            }
        }

        ## Retired 20160621 ## Start ##
        # row_means <- apply(
        #    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))], 1, mean
        # )
        ## Retired 20160621 ## End ##

        # Avoid devison by 0
        row_means[row_means == 0] <- 0.001
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ] / row_means[i])
        }
    }

    # If 'none' or anything else is selected for heatmap processing, The values will be used as 'is' for
    # the heatmap display
    ## Set all Infs to 0 ##
    df.lg2.row.avg.table[df.lg2.row.avg.table == Inf] <- 0
    df.lg2.row.avg.table[df.lg2.row.avg.table == -Inf] <- 0


    # Limit top/bottom values of heatmap display
    df.lg2.row.avg.table[df.lg2.row.avg.table > hm.cut.off] <- hm.cut.off
    df.lg2.row.avg.table[df.lg2.row.avg.table < (-1) * hm.cut.off] <- (-1) * hm.cut.off

    df.lg2.row.avg.table[, "row_id"] <- row.names(df.lg2.row.avg.table)
    ## NOTE: `by.x <- "row_id"` is an assignment passed positionally as `by`; works because both keys are "row_id"
    df.data <- merge(df.data, df.lg2.row.avg.table, by.x <- "row_id", by.y = "row_id")

    df.data <- na.omit(df.data)
    row.names(df.data) <- make.names(df.data[, "row_id"])


    ## Make gene selection for heatmap                                       ##
    # If the selection is provided in the heatmap.genes vector
    # these genes are used
    # Create logFC_cut_off column if not present in dataset
    if (length(grep("logFC_cut_off", names(df.data))) == 0) {
        df.data[["logFC_cut_off"]] <- 0
    }

    ## If any row is flagged logFC_cut_off == 1, restrict the heatmap to the flagged rows
    if (sum(df.data$logFC_cut_off) > 0) {
        df.hm.sel <- df.data[df.data$logFC_cut_off == 1, ]
    } else {
        df.hm.sel <- df.data
    }


    if (heatmap.genes[1] == "" | is.na(heatmap.genes[1])) {
        ## Select gene subset for heatmap based on coefficient of variation
        heatmap.genes <- as.vector(
            unique(
                df.hm.sel[, gene.id.column]
            )
        )
    } else {
        # Make sure all listed gene IDs are present in the dataset
        heatmap.genes <- heatmap.genes[heatmap.genes %in% df.hm.sel[, gene.id.column]]
    }

    # Done selecting heatmap genes #

    # Limiting number of genes for heatmap display accoring to specifications #
    ## Query logFC limitation ##

    # Limit based on Coeficient of variation #
    if (length(heatmap.genes) > n.cluster.genes) {
        dfSel <- df.hm.sel
        # row.names(dfSel) <- NULL
        dfSel <- unique(dfSel[, c("CoVar", "CoVarOrder", gene.id.column)])
        dfSel <- dfSel[order(dfSel$CoVarOrder), ]
        heatmap.genes <- as.vector(dfSel[, gene.id.column])[1:n.cluster.genes]
    }

    # Create df.cluster #
    if (sum(df.data$logFC_cut_off) > 0) {
        df.cluster <- df.data[
            df.data[, gene.id.column] %in% heatmap.genes &
                df.data$logFC_cut_off == 1,
            grep("lg2_avg", names(df.data))
        ]
    } else {
        df.cluster <- df.data[
            df.data[, gene.id.column] %in% heatmap.genes,
            grep("lg2_avg", names(df.data))
        ]
    }


    ## Done selecting genes for heatmap                                          ##
    ###############################################################################

    ###############################################################################
    # Make heatmap function                                                       #
    ###############################################################################

    ## Function definition moved to package ##

    ## Flatening ##
    df.cluster[df.cluster > hm.cut.off] <- hm.cut.off
    df.cluster[df.cluster < (-1) * hm.cut.off] <- (-1) * hm.cut.off
    m.cluster <- data.matrix(df.cluster)
    m.cluster[is.na(m.cluster)] <- 0
    colnames(m.cluster) <- gsub("lg2_avg_", "", colnames(m.cluster))
    # m.cluster[m.cluster == 0] = 0.01

    ## Make col.sorted heatmap ##
    ## NOTE: this column-unsorted result is overwritten by the next call; only the column-clustered result is used
    hm.res <- make.hm(
        m.cluster,
        filename = "",
        k.number = n.hm.cluster,
        n.colors = 20,
        hclust.method = "ward.D2",
        dist.method = "euclidean",
        main = "",
        Colv = FALSE
    )

    ## Make col-clustered heatmap ##
    hm.res <- make.hm(
        m.cluster,
        filename = "",
        k.number = n.hm.cluster,
        n.colors = 20,
        hclust.method = "ward.D2",
        dist.method = "euclidean",
        main = "",
        Colv = TRUE
    )

    ## Extract cluster order ##
    df.clust.order <- data.frame(hm.res$sorted)
    cluster.ordered.sample.vector <- names(df.clust.order)
    df.clust.order[["cluster_order"]] <- 1:nrow(df.clust.order)
    df.clust.order[, "row_id"] <- row.names(df.clust.order)
    df.clust.order <- df.clust.order[, c("row_id", "cluster_order")]

    ## Extract sample order ##
    df.sample.order <- hm.res$sorted
    sampleColClustOrder <- names(data.frame(df.sample.order))
    ## Re-order lg2_avg and norm_counts accordingly ##
    renameVec <- names(df.data)
    # Remove lg2_avg_entries #
    oldLog2AvgEntries <- names(df.data)[grep("lg2_avg", names(df.data))]
    newLog2AvgEntries <- paste0("lg2_avg_", sampleColClustOrder)

    ## Re-order lg2_avg_* / norm_counts_* columns to the clustered sample order, only if the new order covers every existing column
    if (sum(!(oldLog2AvgEntries %in% newLog2AvgEntries)) == 0) {
        renameVec <- renameVec[!(renameVec %in% newLog2AvgEntries)]
        renameVec <- c(
            renameVec,
            newLog2AvgEntries
        )
    }

    # Remove norm_counts #
    oldNormCountsEntries <- names(df.data)[grep("norm_counts_", names(df.data))]
    newNormCountsEntries <- paste0("norm_counts_", sampleColClustOrder)

    if (sum(!(oldNormCountsEntries %in% newNormCountsEntries)) == 0) {
        renameVec <- renameVec[!(renameVec %in% newNormCountsEntries)]
        renameVec <- c(
            renameVec,
            newNormCountsEntries
        )
    }

    ## Reorder columns in df.data ##
    if (sum(!(names(df.data) %in% renameVec)) == 0) {
        df.data <- df.data[, renameVec]
    }

    ## Add to main data table ##
    ## Rows not shown in the heatmap get cluster_order 0
    remove <- as.vector(
        na.omit(
            match(
                df.clust.order[, "row_id"],
                df.data[, "row_id"]
            )
        )
    )

    id.vector <- as.vector(df.data[-remove, "row_id"])
    df.rest <- data.frame(id.vector, rep(0, length(id.vector)))
    names(df.rest) <- names(df.clust.order)
    df.clust.order <- rbind(df.clust.order, df.rest)
    df.data <- merge(df.data, df.clust.order,
        by.x = "row_id",
        by.y = "row_id"
    )
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data <- unique(df.data)

    # Add cluster id
    ## Cluster membership from cutree() in make.hm(); rows not in the heatmap get cluster_id 0
    df.cluster.id <- data.frame(na.omit(hm.res$clusters))
    df.cluster.id[["row_id"]] <- row.names(df.cluster.id)
    names(df.cluster.id) <- c("cluster_id", "row_id")
    df.cluster.id <- df.cluster.id[grep("R", df.cluster.id$row_id), ]
    # Adding all other ids
    row_id <- df.data[!(df.data$row_id %in% df.cluster.id$row_id), "row_id"]
    cluster_id <- rep(0, length(row_id))
    df.add <- rbind(df.cluster.id, data.frame(cluster_id, row_id))

    df.data <- merge(df.data, df.add, by.x = "row_id", by.y = "row_id", all = TRUE)
    df.data[is.na(df.data)] <- ""

    # # Add gene descripton
    # if (!exists("df.anno")){
    #     df.anno <- read.delim(
    #         gene.id.table,
    #         header = TRUE,
    #         sep = "\t",
    #         stringsAsFactors = FALSE
    #     )
    # }
    #
    # # Remove all entries from df.anno that are not present in df.data
    # df.anno <- df.anno[df.anno[,gene.id.column] %in% df.data[,gene.id.column],]
    # if (!add.uniprot.column){
    #     df.anno$uniprot = NULL
    #     df.anno <- unique(df.anno)
    # }
    #
    # df.anno <- unique(df.anno)
    #
    # df.data <- merge(
    #     df.data,
    #     df.anno,
    #     by.x = gene.id.column,
    #     by.y = gene.id.column,
    #     all=TRUE
    # )
    #
    # df.data[is.na(df.data)] = ""
    # df.data = unique(df.data)
    #
    # if (gene.id.column == "mgi_symbol" | gene.id.column == "ENSMUSG") {
    #     ENSG <- "ENSMUSG"
    # } else if (gene.id.column == "hgnc_symbol" | gene.id.column == "ENSG") {
    #     ENSG <- "ENSG"
    # }
    #
    # if (gene.id.column != "mgi_symbol" | gene.id.column != "hgnc_symbol"){
    #     df.data$gene_description <- paste0(
    #         df.data$gene_description,
    #         " (",
    #         df.data[,gene.id.column],
    #         ")"
    #     )
    # }

    ###########################################################################
    ## Deal with PTM datasets                                                ##
    if (length(grep("p_site_env", names(df.data))) > 0) {
        # Trim if the sequence window is to big
        ## Trim windows longer than 15 aa to the central 15 aa, then lower-case all but the central (8th) residue
        length <- nchar(df.data$p_site_env)
        center <- ((length - 1) / 2)
        df.data$p_site_env <- ifelse(
            (length > 15),
            substr(df.data$p_site_env, center - 6, center + 8),
            df.data$p_site_env
        )

        one <- tolower(substr(df.data$p_site_env, 1, 7))
        two <- toupper(substr(df.data$p_site_env, 8, 8))
        three <- tolower(substr(df.data$p_site_env, 9, 16))
        df.data$p_site_env <- paste(one, two, three, sep = "")

        ################################################################################
        # Add ppos columns to datatable
        ################################################################################
        ppos.vec <- c(
            "ppos_minus_7", "ppos_minus_6", "ppos_minus_5", "ppos_minus_4", "ppos_minus_3", "ppos_minus_2", "ppos_minus_1", "ppos",
            "ppos_plus_1", "ppos_plus_2", "ppos_plus_3", "ppos_plus_4", "ppos_plus_5", "ppos_plus_6", "ppos_plus_7"
        )


        # In this dataset not all sequences are associated with an p_site_env
        # df.data[df.data$p_site_env == "", "p_site_env"] = substr(df.data[df.data$p_site_env == "", "sequence_window"], 9,23)

        ## One column per position of the 15-aa window (ppos_minus_7 ... ppos_plus_7)
        for (i in 1:length(ppos.vec)) {
            df.data[[ppos.vec[i]]] <- sapply(
                df.data$p_site_env,
                function(x) substr(x, i, i)
            )
        }

        # Done adding ppos columns
    }
    ## Done dealing with PTM datasets                                        ##
    ###########################################################################

    df.data[is.na(df.data)] <- ""
    df.data <- unique(df.data)
    df.data <- df.data[!is.na(df.data[, gene.id.column]), ]
    df.data[["row_names"]] <- 1:nrow(df.data)
    names(df.data) <- gsub("[.]", "_", names(df.data))
    names(df.data) <- gsub(" ", "_", names(df.data))

    return(df.data)
}

## End of function                                                           ##
###############################################################################

###############################################################################
## (2B) createSettingsFile()                                                 ##
#' Write the PHP settings file (settings.php) for a bioLOGIC website project
#'
#' @description
#' Legacy website helper (Part C, website upload). Builds a PHP `return
#' array(...)` configuration (lab, database tables, heatmap limits, samples,
#' count bar chart, optional timecourse, Venn sliders, PCA and scatterplot
#' columns) and writes it to `<webSiteDir>/<project_id>/settings.php`.
#' Superseded by [createSettingsJSON()].
#'
#' @param obj bioLOGIC object (normally `Obio`). Fields read:
#'   `obj@parameterList$labname`, `$cat.ref.db.table`, `$rnaseqdbTableName`,
#'   `$geneIDcolumn`, `$displayPTMcolumn`, `$heamap.headline.text`,
#'   `$count.table.headline`, `$count.table.sidelabel` and
#'   `obj@dbDetailList$primDataDB`. Default `"object"` is a placeholder that
#'   must be replaced.
#' @param df.data data.frame. Main results table (as uploaded to the
#'   database); its column names supply the `lg2_avg`, Venn and scatterplot
#'   columns. Default `"database.table"` is a placeholder that must be
#'   replaced.
#' @param publicDataset Logical. Sets `public_access` to TRUE/FALSE. Default
#'   `FALSE`.
#' @param defaultXcolName Character or `NULL`. Default x column of the
#'   scatterplot; `NULL` (default) uses the first scatterplot column (but see
#'   `defaultYcolName`).
#' @param defaultYcolName Character or `NULL`. Default y column of the
#'   scatterplot. If `NULL` (default) the code overwrites `defaultXcolName`
#'   with the second scatterplot column and `default-y` stays empty.
#' @param timepointName Character or `NULL`. Name of the time point column in
#'   the design table; if not `NULL`, a timecourse section is built from the
#'   global `Obio@dfDesign` (columns `dataseries`, `sample.id`,
#'   `sample.group`, the time point column and optionally `dataseries_order`,
#'   `ts_color`). Default `NULL` (no timecourse).
#' @param sample.order Character vector of `norm_counts_*` column names in
#'   display order. The default string is a placeholder (code text, not
#'   evaluated) that must be replaced; `""` uses the sorted `norm_counts_`
#'   columns of a global object `database.table`.
#' @param heatmapSampleOrder Character vector of heatmap (`lg2_avg`) column
#'   names used as Venn `experiments`. The default `"lg2_avg vec"` is a
#'   placeholder; `""` uses all `lg2_avg` columns of `df.data`.
#' @param sample.names Character vector of display names, parallel to
#'   `sample.order`. Default `""` derives them from `sample.order` by removing
#'   `norm_counts_` and collapsing `__`.
#' @param count.sample.colors Character vector of colours. The default string
#'   is a placeholder; `""` uses `rainbow()`. Used only when no variable
#'   `sample.colors` exists: the colours are read from `sample.colors` (set by
#'   the house templates) if it can be found.
#' @param ptm.colum Character. Not used. Default `"display_ptm"`.
#' @param count.table.headline Character. Not used (the value comes from
#'   `obj@parameterList$count.table.headline`). Default
#'   `"PTM ratio H/L counts for all samples"`.
#' @param count.table.sidelabel Character. Not used (the value comes from
#'   `obj@parameterList$count.table.sidelabel`). Default `"Counts"`.
#' @param venn.slider.selector.strings Character vector of regular
#'   expressions selecting Venn slider columns of `df.data`. The default is a
#'   single placeholder string (code text) that must be replaced, e.g. by
#'   `c("logFC", "padj")`.
#' @param plot.selection.strings Character vector of regular expressions
#'   selecting scatterplot columns. The default is a single multi-line
#'   placeholder string (code text) that must be replaced, e.g. by
#'   `c("_logFC", "_PCA_", "_lg10p")`.
#' @param webSiteDir Character. Website experiments directory; the project
#'   folder is created here. Default is a hard-coded CAMP path
#'   (`/camp/stp/babs/working/boeings/...`) that must be replaced.
#' @param upper_heatmap_limit Numeric. Heatmap `upper_limit`. Default 3.
#' @param lower_heatmap_limit Numeric. Heatmap `lower_limit`. Default -3.
#' @param heamap.headline.text Character. Not used (the headline comes from
#'   `obj@parameterList$heamap.headline.text`).
#' @param project_id Character. Project folder name below `webSiteDir`.
#'   Default `"project_id"` is a placeholder.
#' @param primDataTable Character. Not used. Default `"p123_rna_seq_table"`.
#' @param pcaDbTable Character or `NULL`. If given, written as the `pca`
#'   table name. Default `NULL`.
#' @param pointer Character. Heatmap pointer label. Default
#'   `"Gene Symbol:"`.
#'
#' @return Invisible `NULL` (the value of the final `sink()`); called for its
#'   side effect.
#' @details
#' * Default-resolving: `""` values of `sample.order`, `count.sample.colors`
#'   and `sample.names` are filled in as described above.
#' * Venn sliders: for every column matched by
#'   `venn.slider.selector.strings`, `slider_min`/`default_low` =
#'   `floor(min)` and `slider_max`/`default_high` = `ceiling(max)`; the name
#'   is the column name from character 11 on (i.e. without `contrast_N_`).
#' * Scatterplot: every column matched by `plot.selection.strings`.
#' * The timecourse block is produced by an internal helper
#'   `createTSparams()` with time point label fixed to `'Day'`.
#' @section Side effects:
#'   Calls `setwd(webSiteDir)` without restoring the working directory;
#'   creates directory `project_id` there and writes
#'   `<webSiteDir>/<project_id>/settings.php` via `sink()` (overwrites).
#'   Reads variables `sample.colors` (if it exists), `Obio` (if
#'   `timepointName` is set) and `database.table` (if `sample.order = ""`).
#' @note Without a variable `sample.colors` the function used to fail; since
#'   0.1.0 it falls back to `count.sample.colors`. Errors if no column
#'   matches `venn.slider.selector.strings`.
#' @examples
#' \dontrun{
#' createSettingsFile(
#'     obj = Obio,
#'     df.data = dfDataTable,
#'     timepointName = NULL,
#'     sample.order = "",
#'     heatmapSampleOrder = "",
#'     venn.slider.selector.strings = c("logFC", "padj"),
#'     plot.selection.strings = c("_logFC", "_PCA_", "_lg10p"),
#'     webSiteDir = "/path/to/biologic/src/experiments",
#'     project_id = Obio@parameterList$project_id
#' )
#' }
#' @seealso [createSettingsJSON()], [createSeuratSettingsFile()],
#'   [create.website.parameters()], [samplesToExcludeFromTSdisplay()]
#' @family website settings functions
#' @export
createSettingsFile <- function(
  obj = "object",
  df.data = "database.table",
  publicDataset = FALSE,
  defaultXcolName = NULL,
  defaultYcolName = NULL,
  timepointName = NULL,
  sample.order = "names(database.table)[grep('norm_counts', names(databse.table))]", # set to "" to go with default sorting
  heatmapSampleOrder = "lg2_avg vec",
  sample.names = "", # default is sample.order
  count.sample.colors = "rainbow(length(sample.order))",
  ptm.colum = "display_ptm",
  count.table.headline = "PTM ratio H/L counts for all samples",
  count.table.sidelabel = "Counts",
  venn.slider.selector.strings = 'c("contrast_x_logFC", "constrast_x_padj")',
  plot.selection.strings = 'c(
    "_logFC",
    "_PCA_",
    "_lg10p"
)',
  webSiteDir = "/camp/stp/babs/working/boeings/Stefan/protocol_files/github/biologic/src/experiments",
  upper_heatmap_limit = 3,
  lower_heatmap_limit = -3,
  heamap.headline.text = "heamap.headline.text",
  project_id = "project_id",
  primDataTable = "p123_rna_seq_table",
  pcaDbTable = NULL,
  pointer = "Gene Symbol:"
) {
    ###############################################################################
    ## Create timecourse string from dfDesign                                    ##

    ## Local helper: builds the PHP timecourse_chart array lines from a design table
    createTSparams <- function(dfDesign = Obio@dfDesign,
                               timepointName = "Timepoint") {
        tsOrder <- as.numeric(sort(unique(dfDesign[, timepointName])))
        scriptVec <- as.vector(NULL, mode = "character")
        scriptVec <- c(
            scriptVec,
            "// New Begin: Timecourse",
            "'timecourse_chart' => array(",
            "    'timepoint_name' => 'Day',",
            "    'display_median' => 'calculate_median',",
            paste0("    'timepoint_array' => array(", paste(tsOrder, collapse = ","), "),"),
            "    'datasets' => array("
        )


        if (length(grep("dataseries_order", names(dfDesign))) > 0) {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order", "ts_color")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- rainbow(length(dataseriesVec))
            }
        } else {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "ts_color")])
                dfO <- dfO[order(dfO$dataseries, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dataseriesVec <- sort(unique(dfDesign$dataseries))
                dataseriesColVec <- rainbow(length(dataseriesVec))
            }
        }


        for (i in 1:length(dataseriesVec)) {
            dfTemp <- unique(
                dfDesign[dfDesign$dataseries == dataseriesVec[i], c("sample.id", "dataseries", "sample.group", timepointName)]
            )

            dfTemp <- dfTemp[order(dfTemp[, timepointName], decreasing = F), ]
            timepointVec <- unique(dfTemp[, timepointName])
            sampleGroupVec <- unique(dfTemp$sample.group)

            scriptVec <- c(
                scriptVec,
                paste0("'", dataseriesVec[i], "' => array("),
                paste0("    'color' => '", dataseriesColVec[i], "',"),
                paste0("    'sample_group' => array(")
            )

            for (j in 1:length(sampleGroupVec)) {
                ## NOTE: dfTemp3 does not depend on j and is recomputed on every iteration
                dfTemp3 <- unique(dfDesign[dfDesign$sample.group %in% sampleGroupVec, c(timepointName, "sample.group")])
                dfTemp3 <- dfTemp3[order(dfTemp3[, timepointName], decreasing = F), ]
                timepointVec <- as.numeric(dfTemp3[, timepointName])

                dfTemp2 <- unique(dfTemp[dfTemp$sample.group == sampleGroupVec[j], ])
                scriptVec <- c(
                    scriptVec,
                    paste0("'", sampleGroupVec[j], "' => array("),
                    paste0("    'timepoint' =>  ", timepointVec[j], ","),
                    paste0("    'sampleDbCols' =>  array("),
                    paste0(
                        sampleCols <- paste0("'norm_counts_", sort(dfTemp2$sample.id), "'"),
                        collapse = ","
                    ),
                    ")),"
                )
            }
            ## Close the sample_group and dataseries arrays after the last sample group
            scriptVec[length(scriptVec)] <- gsub(")),", ")))),", scriptVec[length(scriptVec)])
        }

        ## NOTE: replaces every comma in the last line, not only a trailing one
        scriptVec[length(scriptVec)] <- gsub(",", ")),", scriptVec[length(scriptVec)])

        scriptVec <- c(
            scriptVec,
            "// New End: Timecourse"
        )


        return(scriptVec)
    }

    ## Create timecourse string                                                  ##
    ###############################################################################


    ## Resolve "" defaults; database.table is not an argument and is looked up in the calling/global environment
    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
    }

    ## Colours are taken from a variable named sample.colors (set by the house templates).
    ## If no such variable exists, use count.sample.colors instead of failing.
    if (!exists("sample.colors")) {
        sample.colors <- count.sample.colors
    }

    if (sample.names[1] == "" | is.na(sample.names[1])) {
        sample.names <- gsub("norm_counts_", "", sample.order)
        sample.names <- gsub("__", "_", sample.names)
    }


    settingsPhpVec <- c(
        "<?php",
        "",
        "return array("
    )

    if (publicDataset) {
        settingsPhpVec <- c(
            settingsPhpVec,
            "    'public_access' => TRUE,"
        )
    } else {
        settingsPhpVec <- c(
            settingsPhpVec,
            "    'public_access' => FALSE,"
        )
    }

    settingsPhpVec <- c(
        settingsPhpVec,
        "    'lab' => array(",
        paste0("        'name' => '", obj@parameterList$labname, " DB'"),
        "    ),",
        "",
        "    /*",
        "    * Experiment settings",
        "    */",
        paste0("    'data_db_name' => '", obj@dbDetailList$primDataDB, "',"),
        "    'data_db' => array(",
        paste0("            'cat_table_name' => '", obj@parameterList$cat.ref.db.table, "'"),
        "    ),",
        "",
        paste0("    'rnaseq_db_table' => '", obj@parameterList$rnaseqdbTableName, "',"),
        paste0("    'primary_gene_symbol' => '", obj@parameterList$geneIDcolumn, "',"),
        paste0("    'ptm_display_column' => '", obj@parameterList$displayPTMcolumn, "',"),
        "",
        "    'heatmap' => array(",
        paste0("        'upper_limit' => ", upper_heatmap_limit, ","),
        paste0("        'lower_limit' => ", lower_heatmap_limit, ","),
        paste0("        'headline' => '", obj@parameterList$heamap.headline.text, "',"),
        paste0("        'pointer' => '", pointer, "'"),
        "    ),",
        ""
    )

    ## Add sample array ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    'samples' => array("
    )

    ## NOTE: colours come from `sample.colors` (not count.sample.colors), which must exist outside the function
    for (i in 1:length(sample.order)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            paste0("        '", sample.order[i], "' => array("),
            paste0("            'color' => '", sample.colors[i], "',"),
            paste0("            'name' => '", sample.names[i], "'"),
            "        )"
        )
        if (i < length(sample.order)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }
    settingsPhpVec <- c(
        settingsPhpVec,
        "    ), // End samples array"
    )

    ## Done adding samples ##

    ## Adding barchart parameters ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    // bar chart",
        "    'count_table' => array(",
        paste0("        'headline' => '", obj@parameterList$count.table.headline, "',"),
        paste0("        'sidelabel' => '", obj@parameterList$count.table.sidelabel, "'"),
        "    ),"
    )
    ## Done adding barchart parameters ##

    ## Adding timecourse parameters ##
    if (!is.null(timepointName)) {
        ## NOTE: reads the global object `Obio`, not `obj`
        tempVec <- createTSparams(
            dfDesign = Obio@dfDesign,
            timepointName = timepointName
        )

        settingsPhpVec <- c(
            settingsPhpVec,
            tempVec
        )
    }

    ## Done adding timecourse parameters ##


    ## Adding Venn section ##
    if (heatmapSampleOrder[1] == "") {
        heatmapSampleOrder <- names(df.data)[grep("lg2_avg", names(df.data))]
    }

    heatMapString <- paste(heatmapSampleOrder, collapse = "','")
    heatMapString <- paste0("'", heatMapString, "'")

    settingsPhpVec <- c(
        settingsPhpVec,
        "    // Venn Diagram Parameters",
        "    'venn' => array(",
        paste0("        'experiments' => array(", heatMapString, "),"),
        "",
        "    'table' => array(",
        "        'col_name_start' => 11,",
        "        'low_highlight' => -1,",
        "        'high_highlight' => 1",
        "    ),",
        "",
        "    'selection' => array("
    )

    ## NOTE: vennCols is still empty here, so this numeric conversion has no effect
    vennCols <- as.vector(NULL, mode = "character")

    ## Make sure all venn cols are numeric ##
    df.data[, vennCols] <- apply(df.data[, vennCols], 2, as.numeric)

    for (i in 1:length(venn.slider.selector.strings)) {
        vennCols <- c(
            vennCols,
            names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))]
        )
    }

    ## Venn slider ranges: floor(min) / ceiling(max) per selected column; errors if no column matched (1:0 loop)
    for (i in 1:length(vennCols)) {
        colMax <- ceiling(max(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))
        colMin <- floor(min(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))

        Vname <- vennCols[i]
        Vname <- substr(Vname, 11, 100)
        Vname <- gsub("^_", "", Vname)
        Vname <- gsub("__", "_", Vname)

        if (is.numeric(colMax) & is.numeric(colMin)) {
            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("        '", vennCols[i], "' => array("),
                paste0("            'name' => '", Vname, "',"),
                paste0("            'slider_min' => ", colMin, ","),
                paste0("            'slider_max' => ", colMax, ","),
                paste0("            'default_low' => ", colMin, ","),
                paste0("            'default_high' => ", colMax, ""),
                "        )"
            )
        }

        if (i < length(vennCols)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }

    settingsPhpVec <- c(
        settingsPhpVec,
        "    )", ## Done with venn array
        "    )," ## Done with venn array
    )
    ## Done adding Venn section

    ## Adding scatterplot ##
    scatterCols <- as.vector(NULL, mode = "character")
    for (i in 1:length(plot.selection.strings)) {
        scatterCols <- c(
            scatterCols,
            names(df.data)[grep(plot.selection.strings[i], names(df.data))]
        )
    }

    if (!is.null(pcaDbTable)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            paste0("'pca' => '", pcaDbTable, "',")
        )
    }

    if (length(scatterCols) > 0) {
        if (is.null(defaultXcolName)) {
            defaultXcolName <- scatterCols[1]
        }

        ## NOTE: assigns defaultXcolName (not defaultYcolName); default-y stays empty
        if (is.null(defaultYcolName)) {
            defaultXcolName <- scatterCols[2]
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            "    'scatterplot' => array(",
            paste0("        'default-x' => '", defaultXcolName, "',"),
            paste0("        'default-y' => '", defaultYcolName, "',"),
            "        'selection' => array("
        )

        for (i in 1:length(scatterCols)) {
            Sname <- scatterCols[i]
            Sname <- substr(Sname, 11, 100)
            Sname <- gsub("^_", "", Sname)
            Sname <- gsub("__", "_", Sname)

            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("            '", scatterCols[i], "' => array("),
                paste0("                'name' => '", Sname, "'"),
                "            )"
            )

            if (i < length(scatterCols)) {
                settingsPhpVec[length(settingsPhpVec)] <- paste0(
                    settingsPhpVec[length(settingsPhpVec)], ","
                )
            }
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "        )", # close scatterplot selection array
            "    )", # close scatterplot  array
            "//End scatterplot" # close scatterplot  array
        )
    }

    ## Done adding scatterplot ##

    ## End of file ##
    settingsPhpVec <- c(
        settingsPhpVec,
        ");"
    )

    ###########################################################################
    ## Create settings.php file                                              ##
    ## NOTE: changes the working directory and does not restore it
    setwd(webSiteDir)
    if (!dir.exists(project_id)) {
        dir.create(project_id)
    }


    if (substr(webSiteDir, nchar(webSiteDir), nchar(webSiteDir)) != "/") {
        webSiteDir <- paste0(
            webSiteDir,
            "/"
        )
    }

    FN <- paste0(
        webSiteDir,
        project_id,
        "/settings.php"
    )

    sink(FN)
    for (i in 1:length(settingsPhpVec)) {
        cat(settingsPhpVec[i])
        cat("\n")
    }
    sink()

    ## Done creating settings.php file                                       ##
    ###########################################################################
}

## End: createSettingsFile()                                                 ##
###############################################################################

###############################################################################
## Identify samples to exclude from TS display                              ##
#' Identify samples to exclude from the timecourse display
#'
#' @description
#' Website helper (Part C). Intended to find samples belonging to incomplete
#' time series so that they can be passed to [createSettingsJSON()] as
#' `samplesToExcludeFromTSdisplay`.
#'
#' @param Obio bioLOGIC object. Uses `Obio@dfDesign` with columns
#'   `dataseries`, `sample.id` and the time point column `designTScol`.
#' @param designTScol Character. Name of the time point column in
#'   `Obio@dfDesign`. Default `"timepointName"` is a placeholder that must be
#'   replaced (e.g. `"timepoint"`).
#'
#' @return Character (or factor-derived) vector of `sample.id` values to
#'   exclude, or `NULL` if none.
#' @details
#' * Builds, per dataseries, the sorted unique time points.
#' * A step meant to drop dataseries with fewer than half of the maximum
#'   number of time points has no effect (its result is not assigned).
#' * Time points "missing" from a series are collected and design rows with
#'   those time points are removed; samples not in the remaining rows are
#'   returned. Because of an indexing defect (see note) the collected time
#'   points are generally not the missing ones.
#' @section Side effects:
#'   None.
#' @note The "missing time points" are computed as
#'   `timepointList[[i]][!(allTimepoints %in% timepointList[[i]])]`, which
#'   indexes the series vector, not `allTimepoints`, and can yield `NA` or
#'   wrong time points. Results should be checked by hand.
#' @examples
#' \dontrun{
#' excl <- samplesToExcludeFromTSdisplay(Obio, designTScol = "timepoint")
#' }
#' @seealso [createSettingsJSON()]
#' @family website settings functions
#' @export

samplesToExcludeFromTSdisplay <- function(
  Obio,
  designTScol = "timepointName"
) {
    ## Goal: Find all samples that have incomplete time series

    ## Step 1:
    ## Make a list for each timepoint

    dataseries <- unique(Obio@dfDesign$dataseries)

    timepointList <- list()

    for (i in 1:length(dataseries)) {
        timepoints <- as.vector(sort(unique(Obio@dfDesign[Obio@dfDesign$dataseries == dataseries[i], designTScol])))
        timepointList[[dataseries[i]]] <- timepoints
    }

    ## Step 2: Remove all dataseries with less than half of the timepoints
    ## Idea: remove all dataseries that are only represented in a few timepoints
    ## altogher

    maxLength <- max(unlist(lapply(timepointList, function(x) max(length(x)))))
    halfLength <- round(maxLength / 2)

    ## NOTE: names() returns every name regardless of the test and the subset below is not assigned, so nothing is removed
    keepVec <- names(lapply(timepointList, function(x) length(x) >= halfLength))
    timepointList[keepVec]


    ## Step 2
    ## Identify incomplete timeseries and remove those timepoints

    ## Get all timepoints across all lists ##
    allTimepoints <- sort(unique(unlist(timepointList)))

    ## Identify timepoints that are not present in all lists ##
    missing <- as.vector(NULL, mode = "numeric")
    ## NOTE: indexes timepointList[[i]] by a logical of length(allTimepoints); allTimepoints[...] was probably intended
    for (i in 1:length(timepointList)) {
        missing <- c(
            missing,
            timepointList[[i]][!(allTimepoints %in% timepointList[[i]])]
        )
    }

    ## Define samples to samplesToExcludeFromTSdisplay
    dfDisplay <- Obio@dfDesign
    dfDisplay <- dfDisplay[dfDisplay$dataseries %in% names(timepointList), ]
    if (length(missing) > 0) {
        dfDisplay <- dfDisplay[!(dfDisplay[, designTScol] %in% missing), ]
    }

    displaySampleIDs <- unique(dfDisplay$sample.id)
    excludeSampleIDs <- unique(Obio@dfDesign$sample.id[!(Obio@dfDesign$sample.id %in% displaySampleIDs)])

    if (length(excludeSampleIDs) == 0) {
        excludeSampleIDs <- NULL
    }

    ## Done                                                                      ##
    ###############################################################################
    return(excludeSampleIDs)
}

## End: samples to exclude from TS display                                   ##
###############################################################################

##############################################################################
## (2C) createSettingsJSON()                                                ##
#' Build the JSON settings for a bioLOGIC website project
#'
#' @description
#' Website helper (Part C, website upload). JSON equivalent of
#' [createSettingsFile()]: assembles the website configuration (public access,
#' lab, database tables, heatmap, samples, count table, optional timecourse,
#' Venn sliders, PCA and scatterplot) as a nested list and returns it as
#' pretty-printed JSON. Nothing is written to disk.
#'
#' @param obj bioLOGIC object (normally `Obio`). Fields read:
#'   `obj@parameterList$labname`, `$cat.ref.db.table`, `$rnaseqdbTableName`,
#'   `$geneIDcolumn`, `$displayPTMcolumn`, `$heamap.headline.text`,
#'   `$count.table.headline`, `$count.table.sidelabel` and
#'   `obj@dbDetailList$primDataDB`. Default `"object"` is a placeholder that
#'   must be replaced.
#' @param df.data data.frame. Main results table (as uploaded to the
#'   database); its column names supply the `lg2_avg`, Venn and scatterplot
#'   columns. Default `"database.table"` is a placeholder that must be
#'   replaced.
#' @param publicDataset Logical. Sets `public_access` to TRUE/FALSE. Default
#'   `FALSE`.
#' @param defaultXcolName Character or `NULL`. Default x column of the
#'   scatterplot; `NULL` (default) uses the first scatterplot column (but see
#'   `defaultYcolName`).
#' @param defaultYcolName Character or `NULL`. Default y column of the
#'   scatterplot. If `NULL` (default) the code overwrites `defaultXcolName`
#'   with the second scatterplot column and `default-y` stays empty.
#' @param timepointName Character or `NULL`. Name of the time point column in
#'   the design table; if not `NULL`, a timecourse section is built from the
#'   global `Obio@dfDesign` (columns `dataseries`, `sample.id`,
#'   `sample.group`, the time point column and optionally `dataseries_order`,
#'   `ts_color`). Default `NULL` (no timecourse).
#' @param sample.order Character vector of `norm_counts_*` column names in
#'   display order. The default string is a placeholder (code text, not
#'   evaluated) that must be replaced; `""` uses the sorted `norm_counts_`
#'   columns of a global object `database.table`.
#' @param heatmapSampleOrder Character vector of heatmap (`lg2_avg`) column
#'   names used as Venn `experiments`. The default `"lg2_avg vec"` is a
#'   placeholder; `""` uses all `lg2_avg` columns of `df.data`.
#' @param sample.names Character vector of display names, parallel to
#'   `sample.order`. Default `""` derives them from `sample.order` by removing
#'   `norm_counts_` and collapsing `__`.
#' @param count.sample.colors Character vector of colours. The default string
#'   is a placeholder; `""` uses `rainbow()`. Used only when no variable
#'   `sample.colors` exists: the colours are read from `sample.colors` (set by
#'   the house templates) if it can be found.
#' @param ptm.colum Character. Not used. Default `"display_ptm"`.
#' @param count.table.headline Character. Not used (the value comes from
#'   `obj@parameterList$count.table.headline`). Default
#'   `"PTM ratio H/L counts for all samples"`.
#' @param count.table.sidelabel Character. Not used (the value comes from
#'   `obj@parameterList$count.table.sidelabel`). Default `"Counts"`.
#' @param venn.slider.selector.strings Character vector of regular
#'   expressions selecting Venn slider columns of `df.data`. The default is a
#'   single placeholder string (code text) that must be replaced, e.g. by
#'   `c("logFC", "padj")`.
#' @param plot.selection.strings Character vector of regular expressions
#'   selecting scatterplot columns. The default is a single multi-line
#'   placeholder string (code text) that must be replaced, e.g. by
#'   `c("_logFC", "_PCA_", "_lg10p")`.
#' @param webSiteDir Character. Not used. Default is a hard-coded CAMP path.
#' @param upper_heatmap_limit Numeric. `heatmap$upper_limit`. Default 3.
#' @param lower_heatmap_limit Numeric. `heatmap$lower_limit`. Default -3.
#' @param heamap.headline.text Character. Not used (the headline comes from
#'   `obj@parameterList$heamap.headline.text`).
#' @param project_id Character. Not used. Default `"project_id"`.
#' @param primDataTable Character. Not used. Default `"p123_rna_seq_table"`.
#' @param pcaDbTable Character or `NULL`. If given, stored as `pca`. Default
#'   `NULL`.
#' @param pointer Character. `heatmap$pointer`. Default `"Gene Symbol:"`.
#' @param samplesToExcludeFromTSdisplay Character vector of
#'   `dfDesign$sample.id` values to exclude from the timecourse display
#'   (e.g. from [samplesToExcludeFromTSdisplay()]). Default `NULL`. Note: the
#'   value is currently not passed to the timecourse helper and has no
#'   effect.
#'
#' @return An object of class `json` (character, from
#'   [jsonlite::toJSON()] with `pretty = TRUE, auto_unbox = TRUE`) with
#'   top-level keys `public_access`, `lab` (`name`), `data_db_name`,
#'   `data_db` (`cat_table_name`), `rnaseq_db_table`, `primary_gene_symbol`,
#'   `ptm_display_column`, `heatmap` (`upper_limit`, `lower_limit`,
#'   `headline`, `pointer`), `samples` (per `sample.order` column: `color`,
#'   `name`), `count_table` (`headline`, `sidelabel`), `timecourse_chart`
#'   (only if `timepointName` is set: `timepoint_name`, `display_median`,
#'   `timepoint_array`, `datasets` -> per dataseries `color` and
#'   `sample_group` -> per `<dataseries>_<timepoint>` `timepoint` and
#'   `sampleDbCols`), `venn` (`experiments`, `table`, `selection` -> per
#'   column `name`, `slider_min`, `slider_max`, `default_low`,
#'   `default_high`), `pca` (if `pcaDbTable` is set) and `scatterplot` (if
#'   any column matched: `default-x`, `default-y`, `selection`). Keys whose
#'   value is `NULL` are dropped.
#' @details
#' * Venn slider ranges: `floor(min)` / `ceiling(max)` of each column matched
#'   by `venn.slider.selector.strings`; names are the column name from
#'   character 11 on.
#' * Timecourse colours: `ts_color`, else `dataseries_color`, else
#'   `rainbow()`; series order from `dataseries_order` if present. The time
#'   point unit comes from `Obio@parameterList$timecourse.units`.
#' @section Side effects:
#'   No files written. Reads variables `sample.colors` (if it exists),
#'   `Obio` (if `timepointName` is set) and `database.table` (if
#'   `sample.order = ""`).
#' @note Without a variable `sample.colors` the function used to fail; since
#'   0.1.0 it falls back to `count.sample.colors`. Errors if no column
#'   matches `venn.slider.selector.strings`.
#' @examples
#' \dontrun{
#' json <- createSettingsJSON(
#'     obj = Obio,
#'     df.data = dfDataTable,
#'     timepointName = NULL,
#'     sample.order = "",
#'     heatmapSampleOrder = "",
#'     venn.slider.selector.strings = c("logFC", "padj"),
#'     plot.selection.strings = c("_logFC", "_PCA_", "_lg10p"),
#'     pcaDbTable = Obio@parameterList$PCAdbTableName
#' )
#' writeLines(json, "settings.json")
#' }
#' @seealso [createSettingsFile()], [samplesToExcludeFromTSdisplay()],
#'   [jsonlite::toJSON()]
#' @family website settings functions
#' @export
#' @import jsonlite
createSettingsJSON <- function(
  obj = "object",
  df.data = "database.table",
  publicDataset = FALSE,
  defaultXcolName = NULL,
  defaultYcolName = NULL,
  timepointName = NULL,
  sample.order = "names(database.table)[grep('norm_counts', names(databse.table))]", # set to "" to go with default sorting
  heatmapSampleOrder = "lg2_avg vec",
  sample.names = "", # default is sample.order
  count.sample.colors = "rainbow(length(sample.order))",
  ptm.colum = "display_ptm",
  count.table.headline = "PTM ratio H/L counts for all samples",
  count.table.sidelabel = "Counts",
  venn.slider.selector.strings = 'c("contrast_x_logFC", "constrast_x_padj")',
  plot.selection.strings = 'c(
    "_logFC",
    "_PCA_",
    "_lg10p"
)',
  webSiteDir = "/camp/stp/babs/working/boeings/Stefan/protocol_files/github/biologic/src/experiments",
  upper_heatmap_limit = 3,
  lower_heatmap_limit = -3,
  heamap.headline.text = "heamap.headline.text",
  project_id = "project_id",
  primDataTable = "p123_rna_seq_table",
  pcaDbTable = NULL,
  pointer = "Gene Symbol:",
  samplesToExcludeFromTSdisplay = NULL
) {
    ###############################################################################
    ## Create timecourse string from dfDesign                                    ##
    createTSparams <- function(dfDesign = Obio@dfDesign,
                               timepointName = "Timepoint",
                               samplesToExcludeFromTSdisplay = NULL,
                               timecourse.units = "Days") {
        ## Drop excluded samples (only when the helper receives them)
        if (!is.null(samplesToExcludeFromTSdisplay)) {
            samplesToExcludeFromTSdisplay <- samplesToExcludeFromTSdisplay[samplesToExcludeFromTSdisplay %in% dfDesign$sample.id]
            if (length(samplesToExcludeFromTSdisplay) > 0) {
                dfDesign <- dfDesign[!(dfDesign$sample.id %in% samplesToExcludeFromTSdisplay), ]
            }
        }
        ## Add dataseries timepoint column
        ## tsSampleGroup = "<dataseries>_<timepoint>" identifies one point of one series
        dfDesign[["tsSampleGroup"]] <- paste0(dfDesign$dataseries, "_", dfDesign[, timepointName])

        tsOrder <- as.numeric(sort(unique(dfDesign[, timepointName])))
        # scriptVec <- as.vector(NULL, mode = "character")


        # scriptVec <- c(
        #     scriptVec,
        #     "// New Begin: Timecourse",
        #     "'timecourse_chart' => array(",
        #     "    'timepoint_name' => 'Day',",
        #     "    'display_median' => 'calculate_median',",
        #     paste0("    'timepoint_array' => array(", paste(tsOrder, collapse = ","),"),"),
        #     "    'datasets' => array("
        # )
        datasetsList <- list()


        if (length(grep("dataseries_order", names(dfDesign))) > 0) {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order", "ts_color")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dfO <- unique(dfDesign[, c("dataseries", "dataseries_order")])
                dfO <- dfO[order(dfO$dataseries_order, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- rainbow(length(dataseriesVec))
            }
        } else {
            if (length(grep("ts_color", names(dfDesign))) > 0) {
                dfO <- unique(dfDesign[, c("dataseries", "ts_color")])
                dfO <- dfO[order(dfO$dataseries, decreasing = F), ]
                dataseriesVec <- as.vector(dfO$dataseries)
                dataseriesColVec <- as.vector(dfO$ts_color)
            } else {
                dataseriesVec <- sort(unique(dfDesign$dataseries))

                ## Optional per-series colours from a dataseries_color column
                pos <- grep("dataseries_color", names(dfDesign))
                if (length(pos) == 1) {
                    dfColor <- unique(dfDesign[, c("dataseries", "dataseries_color")])
                    row.names(dfColor) <- dfColor$dataseries
                    dfColor <- dfColor[dataseriesVec, ]
                    dataseriesColVec <- as.vector(dfColor$dataseries_color)
                } else {
                    dataseriesColVec <- rainbow(length(dataseriesVec))
                }
            }
        }


        for (i in 1:length(dataseriesVec)) {
            dfTemp <- unique(
                dfDesign[dfDesign$dataseries == dataseriesVec[i], c("sample.id", "dataseries", "sample.group", timepointName, "tsSampleGroup")]
            )

            dfTemp <- dfTemp[order(dfTemp[, timepointName], decreasing = F), ]
            timepointVec <- unique(dfTemp[, timepointName])


            sampleGroupVec <- unique(dfTemp[, "tsSampleGroup"])

            datasetsList[[dataseriesVec[i]]] <- list(
                "color" = dataseriesColVec[i]
            )

            # scriptVec <- c(
            #     scriptVec,
            #     paste0("'",dataseriesVec[i],"' => array("),
            #     paste0("    'color' => '",dataseriesColVec[i],"',"),
            #     paste0("    'sample_group' => array(")
            # )

            sample_groupList <- list()

            for (j in 1:length(sampleGroupVec)) {
                dfTemp3 <- unique(dfDesign[dfDesign$tsSampleGroup %in% sampleGroupVec, c(timepointName, "tsSampleGroup")])
                dfTemp3 <- dfTemp3[order(dfTemp3[, timepointName], decreasing = F), ]


                timepointVec <- as.numeric(dfTemp3[, timepointName])

                dfTemp2 <- unique(dfTemp[dfTemp$tsSampleGroup == sampleGroupVec[j], ])

                sample_groupList[[sampleGroupVec[j]]] <- list(
                    "timepoint" = timepointVec[j],
                    "sampleDbCols" = paste0("norm_counts_", sort(dfTemp2$sample.id)) # list(
                    # paste0(

                    #    collapse = ","
                    # )
                    # )
                )
            } ## End for loop

            datasetsList[[dataseriesVec[i]]][["sample_group"]] <- sample_groupList
            # scriptVec[length(scriptVec)] <- gsub(")),", ")))),",scriptVec[length(scriptVec)])
        }

        tsList <- list()
        tsList <- list(
            "timepoint_name" = timecourse.units,
            "display_median" = "calculate_median",
            "timepoint_array" = tsOrder,
            "datasets" = datasetsList
        )

        # scriptVec[length(scriptVec)] <- gsub(",", ")),",scriptVec[length(scriptVec)])
        # tsList[["datasets"]] = datasetsList


        return(tsList)
    }

    ##                                                                           ##
    ###############################################################################

    jsonList <- list()
    ###############################################################################
    ## Public access                                                             ##
    if (publicDataset) {
        jsonList[["public_access"]] <- TRUE
    } else {
        jsonList[["public_access"]] <- FALSE
    }
    ##                                                                           ##
    ###############################################################################


    ###############################################################################
    ## Base parameters                                                           ##

    ## Resolve "" defaults; database.table is not an argument and is looked up in the calling/global environment
    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
    }

    ## Colours are taken from a variable named sample.colors (set by the house templates).
    ## If no such variable exists, use count.sample.colors instead of failing.
    if (!exists("sample.colors")) {
        sample.colors <- count.sample.colors
    }

    if (sample.names[1] == "" | is.na(sample.names[1])) {
        sample.names <- gsub("norm_counts_", "", sample.order)
        sample.names <- gsub("__", "_", sample.names)
    }

    jsonList[["lab"]] <- list(
        "name" = obj@parameterList$labname
    )

    jsonList[["data_db_name"]] <- obj@dbDetailList$primDataDB


    jsonList[["data_db"]] <- list(
        "cat_table_name" = obj@parameterList$cat.ref.db.table
    )

    jsonList[["rnaseq_db_table"]] <- obj@parameterList$rnaseqdbTableName
    jsonList[["primary_gene_symbol"]] <- obj@parameterList$geneIDcolumn
    jsonList[["ptm_display_column"]] <- obj@parameterList$displayPTMcolumn
    jsonList[["heatmap"]] <- list(
        "upper_limit" = upper_heatmap_limit,
        "lower_limit" = lower_heatmap_limit,
        "headline" = obj@parameterList$heamap.headline.text,
        "pointer" = pointer
    )


    ###############################################################################
    ## Create sampe list                                                         ##
    samplesList <- list()

    ## NOTE: colours come from `sample.colors` (not count.sample.colors), which must exist outside the function
    for (i in 1:length(sample.order)) {
        samplesList[[sample.order[i]]] <- list(
            "color" = sample.colors[i],
            "name" = sample.names[i]
        )
    }

    jsonList[["samples"]] <- samplesList
    ##                                                                           ##
    ###############################################################################

    ###############################################################################
    ## Add barchart parameters                                                   ##
    jsonList[["count_table"]] <- list(
        "headline" = obj@parameterList$count.table.headline,
        "sidelabel" = obj@parameterList$count.table.sidelabel
    )


    ## Done                                                                      ##
    ###############################################################################

    ###############################################################################
    ## Timecourse parameters                                                     ##


    if (!is.null(timepointName)) {
        ## NOTE: reads global `Obio`; samplesToExcludeFromTSdisplay is not passed on, so it has no effect
        tsList <- createTSparams(
            dfDesign = Obio@dfDesign,
            timepointName = timepointName,
            timecourse.units = Obio@parameterList$timecourse.units
        )

        jsonList[["timecourse_chart"]] <- tsList
    }


    ## Done                                                                      ##
    ###############################################################################

    ###############################################################################
    ## Venn parameters                                                           ##

    if (heatmapSampleOrder[1] == "") {
        heatmapSampleOrder <- names(df.data)[grep("lg2_avg", names(df.data))]
    }

    heatMapString <- paste(heatmapSampleOrder, collapse = '\\",\\"')
    # heatMapString <- paste0("'", heatMapString,"'")

    vennList <- list(
        "experiments" = heatmapSampleOrder,
        "table" = list(
            "col_name_start" = 11,
            "low_highlight" = -1,
            "high_highlight" = 1
        )
    )

    ## Make selectionList
    selectionList <- list()

    ## NOTE: vennCols is still empty here, so this numeric conversion has no effect
    vennCols <- as.vector(NULL, mode = "character")

    ## Make sure all venn cols are numeric ##
    df.data[, vennCols] <- apply(df.data[, vennCols], 2, as.numeric)

    for (i in 1:length(venn.slider.selector.strings)) {
        vennCols <- c(
            vennCols,
            names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))]
        )
    }

    for (i in 1:length(vennCols)) {
        colMax <- ceiling(max(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))
        colMin <- floor(min(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))

        Vname <- vennCols[i]
        Vname <- substr(Vname, 11, 100)
        Vname <- gsub("^_", "", Vname)
        Vname <- gsub("__", "_", Vname)

        if (is.numeric(colMax) & is.numeric(colMin)) {
            selectionList[[vennCols[i]]] <- list(
                "name" = Vname,
                "slider_min" = colMin,
                "slider_max" = colMax,
                "default_low" = colMin,
                "default_high" = colMax
            )
        } # end if
    }

    vennList[["selection"]] <- selectionList

    jsonList[["venn"]] <- vennList


    ## Done                                                                      ##
    ###############################################################################

    ###############################################################################
    ## Add PCA                                                                   ##
    if (!is.null(pcaDbTable)) {
        jsonList[["pca"]] <- pcaDbTable
    }

    ## Done                                                                      ##
    ###############################################################################

    ###############################################################################
    ## Add scatterplot                                                           ##


    scatterCols <- as.vector(NULL, mode = "character")
    for (i in 1:length(plot.selection.strings)) {
        scatterCols <- c(
            scatterCols,
            names(df.data)[grep(plot.selection.strings[i], names(df.data))]
        )
    }

    if (length(scatterCols) > 0) {
        scatterplotList <- list()
        if (is.null(defaultXcolName)) {
            defaultXcolName <- scatterCols[1]
        }

        ## NOTE: assigns defaultXcolName (not defaultYcolName); default-y stays NULL
        if (is.null(defaultYcolName)) {
            defaultXcolName <- scatterCols[2]
        }

        scatterplotList[["default-x"]] <- defaultXcolName
        scatterplotList[["default-y"]] <- defaultYcolName

        selectionList <- list()


        for (i in 1:length(scatterCols)) {
            Sname <- scatterCols[i]
            Sname <- substr(Sname, 11, 100)
            Sname <- gsub("^_", "", Sname)
            Sname <- gsub("__", "_", Sname)
            selectionList[[scatterCols[i]]] <- list(
                "name" = Sname
            )
        }

        scatterplotList[["selection"]] <- selectionList
        jsonList[["scatterplot"]] <- scatterplotList
    }

    ## Done                                                                      ##
    ###############################################################################
    ## auto_unbox = TRUE writes length-1 vectors as JSON scalars
    json <- jsonlite::toJSON(jsonList, pretty = TRUE, auto_unbox = TRUE)
    return(json)
}

## End: createSettingsFile()                                                 ##
###############################################################################

###############################################################################
##                                                                           ##
###############################################################################
##
#' Write a PHP settings file for a single-cell (Seurat) website project
#'
#' @description
#' Website helper for single-cell projects. Same output format as
#' [createSettingsFile()] (without public-access flag and timecourse), but
#' all settings are passed as arguments instead of being read from a bioLOGIC
#' object. Writes `<webSiteDir>/<project_id>/settings.php`.
#'
#' @param labname Character. Lab name; written as `'<labname> DB'`. Default
#'   `"labname"` is a placeholder.
#' @param prim.data.db Character. Used only when no variable `primDataDB`
#'   exists (the code reads `primDataDB` if it can be found). Default
#'   `"primDataDB"`.
#' @param cat.ref.db.table Character. Category reference table name. Default
#'   is a placeholder.
#' @param rnaseqdbTableName Character. Main data table name. Default is a
#'   placeholder.
#' @param geneIDcolumn Character. Primary gene symbol column. Default is a
#'   placeholder.
#' @param displayPTMcolumn Character. PTM display column. Default `""`.
#' @param heatmap.headline.text Character. Not used (the code uses
#'   `heamap.headline.text`). Default `"Heatmap"`.
#' @param count.table.headline Character. Count bar chart headline. Default
#'   `""`.
#' @param count.table.sidelabel Character. Count bar chart y label. Default
#'   `""`.
#' @param df.data data.frame. Main data table; its column names supply the
#'   `lg2_avg`, Venn and scatterplot columns. Default `"database.table"` is a
#'   placeholder that must be replaced.
#' @param defaultXcolName Character or `NULL`. Default x column of the
#'   scatterplot; `NULL` uses the first scatterplot column (but see
#'   `defaultYcolName`).
#' @param defaultYcolName Character or `NULL`. If `NULL` (default) the code
#'   overwrites `defaultXcolName` with the second scatterplot column and
#'   `default-y` stays empty.
#' @param sample.order Character vector of sample column names in display
#'   order. The default string is a placeholder (code text); `""` uses the
#'   sorted `norm_counts_` columns of a global object `database.table`.
#' @param heatmapSampleOrder Character vector of `lg2_avg` columns for the
#'   Venn `experiments`. Default `"lg2_avg vec"` is a placeholder; `""` uses
#'   all `lg2_avg` columns of `df.data`.
#' @param sample.names Character vector of display names. Default `""`
#'   derives them from `sample.order`.
#' @param count.sample.colors Character vector of colours. The default string
#'   is a placeholder; `""` uses `rainbow()`. Not used for the output (see
#'   Side effects).
#' @param ptm.colum Character. Not used. Default `"display_ptm"`.
#' @param venn.slider.selector.strings Character vector of regular
#'   expressions for Venn slider columns. The default is a single placeholder
#'   string that must be replaced.
#' @param plot.selection.strings Character vector of regular expressions for
#'   scatterplot columns. The default is a single placeholder string that
#'   must be replaced.
#' @param webSiteDir Character. Website experiments directory. Default is a
#'   hard-coded CAMP path that must be replaced.
#' @param upper_heatmap_limit Numeric. Default 3.
#' @param lower_heatmap_limit Numeric. Default -3.
#' @param heamap.headline.text Character. Heatmap headline written to the
#'   file. Default `"heamap.headline.text"` is a placeholder.
#' @param project_id Character. Project folder name below `webSiteDir`.
#' @param primDataTable Character. Not used.
#' @param pcaDbTable Character or `NULL`. If given, written as the `pca`
#'   table. Default `NULL`.
#' @param pointer Character. Heatmap pointer label. Default
#'   `"Gene Symbol:"`.
#'
#' @return Invisible `NULL` (value of the final `sink()`); called for its side
#'   effect.
#' @details
#' Same layout and Venn/scatterplot rules as [createSettingsFile()]: Venn
#' sliders span `floor(min)` to `ceiling(max)` of each matched column and
#' display names drop the first 10 characters of the column name.
#' @section Side effects:
#'   Calls `setwd(webSiteDir)` without restoring it; creates directory
#'   `project_id` and writes `<webSiteDir>/<project_id>/settings.php`
#'   (overwrites). Reads variables `primDataDB` and `sample.colors` (if they
#'   exist) and `database.table` (if `sample.order = ""`).
#' @note Without variables `primDataDB` / `sample.colors` the function used to
#'   fail; since 0.1.0 it falls back to `prim.data.db` / `count.sample.colors`.
#'   Errors if no column matches `venn.slider.selector.strings`.
#' @examples
#' \dontrun{
#' createSeuratSettingsFile(
#'     labname = "Smith",
#'     cat.ref.db.table = "smith_lab_categories",
#'     rnaseqdbTableName = "sc123_data_table",
#'     geneIDcolumn = "gene",
#'     df.data = dfDataTable,
#'     sample.order = "",
#'     heatmapSampleOrder = "",
#'     venn.slider.selector.strings = c("logFC", "padj"),
#'     plot.selection.strings = c("_logFC", "_UMAP_"),
#'     webSiteDir = "/path/to/biologic/src/experiments",
#'     project_id = "sc123"
#' )
#' }
#' @seealso [createSettingsFile()], [createSettingsJSON()]
#' @family website settings functions
#' @export
createSeuratSettingsFile <- function(
  # obj = "object",
  labname = "labname",
  prim.data.db = "primDataDB",
  cat.ref.db.table = "cat.ref.db.table",
  rnaseqdbTableName = "rnaseqdbTableName",
  geneIDcolumn = "geneIDcolumn",
  displayPTMcolumn = "",
  heatmap.headline.text = "Heatmap",
  count.table.headline = "",
  count.table.sidelabel = "",
  df.data = "database.table",
  defaultXcolName = NULL,
  defaultYcolName = NULL,
  sample.order = "names(database.table)[grep('norm_counts', names(databse.table))]", # set to "" to go with default sorting
  heatmapSampleOrder = "lg2_avg vec",
  sample.names = "", # default is sample.order
  count.sample.colors = "rainbow(length(sample.order))",
  ptm.colum = "display_ptm",
  venn.slider.selector.strings = 'c("contrast_x_logFC", "constrast_x_padj")',
  plot.selection.strings = 'c(
    "_logFC",
    "_PCA_",
    "_lg10p"
)',
  webSiteDir = "/camp/stp/babs/working/boeings/Stefan/protocol_files/github/biologic/src/experiments",
  upper_heatmap_limit = 3,
  lower_heatmap_limit = -3,
  heamap.headline.text = "heamap.headline.text",
  project_id = "project_id",
  primDataTable = "p123_rna_seq_table",
  pcaDbTable = NULL,
  pointer = "Gene Symbol:"
) {
    ## data_db_name is read from a variable named primDataDB (set by the house templates).
    ## If no such variable exists, use the prim.data.db argument instead of failing.
    if (!exists("primDataDB")) {
        primDataDB <- prim.data.db
    }

    ## Resolve "" defaults; database.table is not an argument and is looked up in the calling/global environment
    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
    }

    ## Colours are taken from a variable named sample.colors (set by the house templates).
    ## If no such variable exists, use count.sample.colors instead of failing.
    if (!exists("sample.colors")) {
        sample.colors <- count.sample.colors
    }

    if (sample.names[1] == "" | is.na(sample.names[1])) {
        sample.names <- gsub("norm_counts_", "", sample.order)
        sample.names <- gsub("__", "_", sample.names)
    }

    ## NOTE: uses `primDataDB` (global) instead of prim.data.db, and heamap.headline.text instead of heatmap.headline.text
    settingsPhpVec <- c(
        "<?php",
        "",
        "return array(",
        "    'lab' => array(",
        paste0("        'name' => '", labname, " DB'"),
        "    ),",
        "",
        "    /*",
        "    * Experiment settings",
        "    */",
        paste0("    'data_db_name' => '", primDataDB, "',"),
        "    'data_db' => array(",
        paste0("            'cat_table_name' => '", cat.ref.db.table, "'"),
        "    ),",
        "",
        paste0("    'rnaseq_db_table' => '", rnaseqdbTableName, "',"),
        paste0("    'primary_gene_symbol' => '", geneIDcolumn, "',"),
        paste0("    'ptm_display_column' => '", displayPTMcolumn, "',"),
        "",
        "    'heatmap' => array(",
        paste0("        'upper_limit' => ", upper_heatmap_limit, ","),
        paste0("        'lower_limit' => ", lower_heatmap_limit, ","),
        paste0("        'headline' => '", heamap.headline.text, "',"),
        paste0("        'pointer' => '", pointer, "'"),
        "    ),",
        ""
    )

    ## Add sample array ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    'samples' => array("
    )

    ## NOTE: colours come from `sample.colors` (not count.sample.colors), which must exist outside the function
    for (i in 1:length(sample.order)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            paste0("        '", sample.order[i], "' => array("),
            paste0("            'color' => '", sample.colors[i], "',"),
            paste0("            'name' => '", sample.names[i], "'"),
            "        )"
        )
        if (i < length(sample.order)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }
    settingsPhpVec <- c(
        settingsPhpVec,
        "    ), // End samples array"
    )

    ## Done adding samples ##

    ## Adding barchart parameters ##
    settingsPhpVec <- c(
        settingsPhpVec,
        "    // bar chart",
        "    'count_table' => array(",
        paste0("        'headline' => '", count.table.headline, "',"),
        paste0("        'sidelabel' => '", count.table.sidelabel, "'"),
        "    ),"
    )
    ## Done adding barchart parameters ##

    ## Adding Venn section ##
    if (heatmapSampleOrder[1] == "") {
        heatmapSampleOrder <- names(df.data)[grep("lg2_avg", names(df.data))]
    }

    heatMapString <- paste(heatmapSampleOrder, collapse = "','")
    heatMapString <- paste0("'", heatMapString, "'")

    settingsPhpVec <- c(
        settingsPhpVec,
        "    // Venn Diagram Parameters",
        "    'venn' => array(",
        paste0("        'experiments' => array(", heatMapString, "),"),
        "",
        "    'table' => array(",
        "        'col_name_start' => 11,",
        "        'low_highlight' => -1,",
        "        'high_highlight' => 1",
        "    ),",
        "",
        "    'selection' => array("
    )

    ## NOTE: vennCols is still empty here, so this numeric conversion has no effect
    vennCols <- as.vector(NULL, mode = "character")

    ## Make sure all venn cols are numeric ##
    df.data[, vennCols] <- apply(df.data[, vennCols], 2, as.numeric)

    for (i in 1:length(venn.slider.selector.strings)) {
        vennCols <- c(
            vennCols,
            names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))]
        )
    }

    for (i in 1:length(vennCols)) {
        colMax <- ceiling(max(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))
        colMin <- floor(min(as.numeric(df.data[, vennCols[i]]), na.rm = TRUE))

        Vname <- vennCols[i]
        Vname <- substr(Vname, 11, 100)
        Vname <- gsub("^_", "", Vname)
        Vname <- gsub("__", "_", Vname)

        if (is.numeric(colMax) & is.numeric(colMin)) {
            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("        '", vennCols[i], "' => array("),
                paste0("            'name' => '", Vname, "',"),
                paste0("            'slider_min' => ", colMin, ","),
                paste0("            'slider_max' => ", colMax, ","),
                paste0("            'default_low' => ", colMin, ","),
                paste0("            'default_high' => ", colMax, ""),
                "        )"
            )
        }

        if (i < length(vennCols)) {
            settingsPhpVec[length(settingsPhpVec)] <- paste0(
                settingsPhpVec[length(settingsPhpVec)], ","
            )
        }
    }

    settingsPhpVec <- c(
        settingsPhpVec,
        "    )", ## Done with venn array
        "    )," ## Done with venn array
    )
    ## Done adding Venn section

    ## Adding scatterplot ##
    scatterCols <- as.vector(NULL, mode = "character")
    for (i in 1:length(plot.selection.strings)) {
        scatterCols <- c(
            scatterCols,
            names(df.data)[grep(plot.selection.strings[i], names(df.data))]
        )
    }

    if (!is.null(pcaDbTable)) {
        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            paste0("'pca' => '", pcaDbTable, "',")
        )
    }

    if (length(scatterCols) > 0) {
        if (is.null(defaultXcolName)) {
            defaultXcolName <- scatterCols[1]
        }

        ## NOTE: assigns defaultXcolName (not defaultYcolName); default-y stays empty
        if (is.null(defaultYcolName)) {
            defaultXcolName <- scatterCols[2]
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "    // Scatterplot Parameters",
            "    'scatterplot' => array(",
            paste0("        'default-x' => '", defaultXcolName, "',"),
            paste0("        'default-y' => '", defaultYcolName, "',"),
            "        'selection' => array("
        )

        for (i in 1:length(scatterCols)) {
            Sname <- scatterCols[i]
            Sname <- substr(Sname, 11, 100)
            Sname <- gsub("^_", "", Sname)
            Sname <- gsub("__", "_", Sname)

            settingsPhpVec <- c(
                settingsPhpVec,
                paste0("            '", scatterCols[i], "' => array("),
                paste0("                'name' => '", Sname, "'"),
                "            )"
            )

            if (i < length(scatterCols)) {
                settingsPhpVec[length(settingsPhpVec)] <- paste0(
                    settingsPhpVec[length(settingsPhpVec)], ","
                )
            }
        }

        settingsPhpVec <- c(
            settingsPhpVec,
            "        )", # close scatterplot selection array
            "    )", # close scatterplot  array
            "//End scatterplot" # close scatterplot  array
        )
    }

    ## Done adding scatterplot ##

    ## End of file ##
    settingsPhpVec <- c(
        settingsPhpVec,
        ");"
    )

    ###########################################################################
    ## Create settings.php file                                              ##
    ## NOTE: changes the working directory and does not restore it
    setwd(webSiteDir)
    if (!dir.exists(project_id)) {
        dir.create(project_id)
    }


    if (substr(webSiteDir, nchar(webSiteDir), nchar(webSiteDir)) != "/") {
        webSiteDir <- paste0(
            webSiteDir,
            "/"
        )
    }

    FN <- paste0(
        webSiteDir,
        project_id,
        "/settings.php"
    )

    sink(FN)
    for (i in 1:length(settingsPhpVec)) {
        cat(settingsPhpVec[i])
        cat("\n")
    }
    sink()

    ## Done creating settings.php file                                       ##
    ###########################################################################
}

## End Function add2labCatSelectionDBtable()                                 ##
###############################################################################

###############################################################################
## (2) Create.website.parameters                                             ##
###############################################################################
#' Create the legacy PHP website configuration (layout.ini.php) and download table
#'
#' @description
#' Legacy website helper (Part C, website upload). Creates the project folder
#' `<webSiteDir><project_id>/` (and `outputs/`), writes the tab-separated
#' download table and a PHP configuration file `layout.ini.php` with
#' database, sample, Venn, heatmap, plot, GSEA/timecourse and category
#' settings for the bioLOGIC website.
#'
#' @param df.data data.frame. Website data table (e.g. from
#'   [datatable.to.website.ptm()]); column names drive the generated arrays.
#' @param gene.id.column Character. Primary gene symbol column. Also selects
#'   `$ensembl_id` (`"ENSG"` for `"hgnc_symbol"`, else `"ENSMUSG"`) and
#'   `$taxon_id` (`"mgi_symbol"` = 10090, `"Dmel_symbol"` = 7227, else 9606).
#'   Default `"hgnc_symbol"`.
#' @param ptm.colum Character. PTM display column; if non-empty the plot
#'   selection uses `logFC`/`int` columns and a motif array is written.
#'   Default `"display_ptm"`.
#' @param lab_id Character. Written as `$lab_id`. Default `"st_lab"`.
#' @param user_ids Character vector. Fallback `$user_id_array`. Default
#'   `c("project", "st_lab_all", "thomas.mercer")`.
#' @param project_id Character. Project folder name and `$project_id`.
#'   Default `"stl1"`.
#' @param download_result_table Character. File stem of the download table
#'   (`.txt` is appended; an `outputs/` prefix creates that folder). Also
#'   written as `$download_result_table`. Default
#'   `"20160823.logFC.datatable.txt"`.
#' @param download_cat_enrichment_table Character. Written as
#'   `$download_cat_enrichment_table`.
#' @param database Character. Data database name (`$database`). Default
#'   `"stl_data"`.
#' @param reference_categories_db Character. Written as both
#'   `$cat_database` and `$ref_database`. Default
#'   `"reference_categories_db_new"`.
#' @param labname Character. `$labname`. Default `"Tooze"`.
#' @param rnaseqdbTableName Character (no default). Main data table name
#'   (`$rnaseq_db_table`).
#' @param lab.categories.table Character. `$lab_category_table`. Default
#'   `"st_lab_categories"`.
#' @param sample.order Character vector of count columns in display order.
#'   Default: all `norm_counts_` columns of `df.data`; `""` uses all columns
#'   containing `counts`.
#' @param count.sample.colors Character vector of sample colours. If `""`
#'   (default) or of a different length than `sample.order`, a
#'   `RColorBrewer` Set1 ramp is used.
#' @param count.table.headline Character. `$count_table_headline`.
#' @param count.column.chart.x.axis.label Character. Count chart x label.
#'   Default `"hrs"`.
#' @param count.table.sidelabel Character. Count chart y label and
#'   `$count_table_sidelabel`. Default `"Counts"`.
#' @param webSiteDir Character. Website root; must end with `/`. Default
#'   `"C:/xampp/htdocs/"` (hard-coded local path).
#' @param heamap.headline.text Character. Heatmap headline (wrapped in
#'   `<h2>`). Default `"log2FC(SILAC) Heatmap"`.
#' @param upper_heatmap_limit Numeric. Default 3.
#' @param lower_heatmap_limit Numeric. Default -3.
#' @param slider.selection.name Character. `$slider_selection_name`. Default
#'   `"logFC"`.
#' @param presentation.file Character. If non-empty, written as
#'   `$download_presentation` together with `number_of_slides`. Default `""`.
#' @param number_of_slides Number of slides of `presentation.file`. Default
#'   `""`.
#' @param default.sequence Character. Default motif (one array entry per
#'   character) when `ptm.colum` is non-empty. Default `"_____ARK_______"`.
#' @param use.logFC.columns.for.heatmap Logical. If `TRUE`, the heatmap
#'   experiment array uses `contrast*logFC_*` columns, otherwise `lg2_avg_*`
#'   columns. Default `FALSE`.
#' @param peptide.view.link Character. If non-empty, written as
#'   `$peptide_view_link`. Default `""`.
#' @param create.2d.scatterplot.button Logical. Writes
#'   `$create_2d_scatterplot_button=TRUE` if `TRUE`. Default `FALSE`.
#' @param low_highlight,high_highlight Numeric. Table highlight thresholds.
#'   Defaults -1 and 1.
#' @param display.qc Logical. `$display_qc`. Default `FALSE`.
#' @param display.pca Logical. `$display_pca`; if `TRUE` also writes
#'   `$pca_db_table`. Default `FALSE`.
#' @param display.report Logical. `$display_report` (plus report database
#'   settings if `TRUE`). Default `FALSE`.
#' @param pca.table.name Character. PCA table name. Default `""`.
#' @param gsea.cat.lines Character vector of PHP lines inserted verbatim as
#'   the GSEA section, or `NA` (default) for a "Not set." placeholder.
#' @param timecourse.cat.lines Character vector of PHP lines inserted
#'   verbatim as the timecourse section, or `NA` (default).
#' @param venn.slider.selector.strings Character vector of regular
#'   expressions selecting Venn columns. Default
#'   `c("contrast_x_logFC", "constrast_x_padj")` (template placeholders).
#' @param plot.selection.strings Character vector of regular expressions for
#'   the 2D-plot columns, or `NA` (default) to use all `contrast` columns (or
#'   `logFC`/`int` columns for PTM data), minus `logFC_cut_off`.
#' @param plate.view.db.table Character or `NA`. If set together with
#'   `plate.view.column.vec`, a plate-view section is written.
#' @param plate.view.column.vec Character vector or `NA`. Plate-view columns.
#' @param cat.seletion.table.vec Character vector of length 2: category
#'   selection database and table. The default
#'   is `c("reference_categories_db_new", "cat_selection_default")` (until
#'   0.1.0 it had a trailing comma and failed when evaluated).
#' @param localhost Character. Database host written for the
#'   `distii/dist.txt` password branch. Default `"localhost"`.
#' @param createOutputFile Logical. If `TRUE` (default), write the download
#'   table.
#'
#' @return Invisible `NULL` (value of the final `sink()`); called for its side
#'   effects.
#' @details
#' * Download table: `df.data` without `row_names`, `row_id`,
#'   `for_GSEA_gene_chip`, `entrezgene`, `associated_gene_name`,
#'   `cluster_order`, `cluster_id` and `lg2_avg*` columns, with
#'   `contrast_1_` ... `contrast_9_`, `contrast_x_`, `contrast_X_` removed
#'   from names; de-duplicated.
#' * Venn slider arrays: `padj` columns 0..1 (default high 0.05 for the first
#'   column only); other columns `round(min - 1)` .. `round(max + 1)`.
#' * `$all_genes` lists all non-empty unique gene IDs.
#' @section Side effects:
#'   Calls `setwd()` and leaves the working directory at
#'   `<webSiteDir><project_id>`. Creates that directory and `outputs/`.
#'   Writes `<download_result_table>.txt` (if `createOutputFile`) and
#'   `layout.ini.php` (via `sink()`, overwriting) in it. Prints a
#'   "Convert ... to .xlsx." message. Attaches `RColorBrewer` with
#'   `library()`. The generated PHP contains a hard-coded database host
#'   (`clvd0-db-u-t-08.thecrick.test`) and user (`biologic_website`).
#' @note `cat.seletion.table.vec` must be supplied (see above). Errors if no
#'   column matches `venn.slider.selector.strings`.
#' @examples
#' \dontrun{
#' create.website.parameters(
#'     df.data = dfWeb,
#'     gene.id.column = "mgi_symbol",
#'     ptm.colum = "",
#'     lab_id = "smith_lab",
#'     project_id = "p123",
#'     download_result_table = "outputs/p123.result.table",
#'     database = "smith_data",
#'     labname = "Smith",
#'     rnaseqdbTableName = "p123_rna_seq_table",
#'     webSiteDir = "/path/to/htdocs/",
#'     venn.slider.selector.strings = c("logFC", "padj"),
#'     cat.seletion.table.vec = c("reference_categories_db_new", "cat_selection_default")
#' )
#' }
#' @seealso [datatable.to.website.ptm()], [createSettingsFile()]
#' @family website settings functions
#' @export
create.website.parameters <- function(
  df.data,
  gene.id.column = "hgnc_symbol",
  ptm.colum = "display_ptm",
  lab_id = "st_lab",
  user_ids = c("project", "st_lab_all", "thomas.mercer"),
  project_id = "stl1",
  download_result_table = "20160823.logFC.datatable.txt",
  download_cat_enrichment_table = "p50.interesting.categories.txt",
  database = "stl_data",
  reference_categories_db = "reference_categories_db_new",
  labname = "Tooze",
  rnaseqdbTableName,
  lab.categories.table = "st_lab_categories",
  sample.order = names(df.data)[grepl("norm_counts_", names(df.data))],
  # set to "" to go with default sorting
  count.sample.colors = "",
  count.table.headline = "PTM ratio H/L counts for all samples",
  count.column.chart.x.axis.label = "hrs",
  count.table.sidelabel = "Counts",
  webSiteDir = "C:/xampp/htdocs/",
  heamap.headline.text = "log2FC(SILAC) Heatmap",
  upper_heatmap_limit = 3,
  lower_heatmap_limit = -3,
  slider.selection.name = "logFC",
  presentation.file = "",
  number_of_slides = "",
  default.sequence = "_____ARK_______",
  use.logFC.columns.for.heatmap = FALSE,
  peptide.view.link = "",
  create.2d.scatterplot.button = FALSE,
  low_highlight = -1,
  high_highlight = 1,
  display.qc = FALSE,
  display.pca = FALSE,
  display.report = FALSE,
  pca.table.name = "",
  gsea.cat.lines = NA,
  timecourse.cat.lines = NA,
  venn.slider.selector.strings = c("contrast_x_logFC", "constrast_x_padj"),
  plot.selection.strings = NA, # strings to grep from col names for plot display
  plate.view.db.table = NA,
  plate.view.column.vec = NA,
  cat.seletion.table.vec = c(
      "reference_categories_db_new",
      "cat_selection_default"
  ),
  localhost = "localhost",
  createOutputFile = TRUE
) {
    #############################################################################
    ## Create login.ini.php                                                    ##
    #############################################################################

    ## NOTE: changes the working directory (left at webSiteDir/project_id); webSiteDir must end with "/"
    setwd(webSiteDir)
    dirExist <- length(grep(paste0("^", project_id, "$"), list.files()))

    if (dirExist == 0) {
        dir.create(paste(webSiteDir, project_id, sep = ""))
    }

    ## Create outputs ##
    setwd(paste(webSiteDir, project_id, sep = ""))
    ## NOTE: partial match - any file name containing "outputs" counts as present
    dirExist <- length(grep("outputs", list.files()))

    if (dirExist == 0) {
        dir.create(paste(webSiteDir, project_id, "/outputs", sep = ""))
    }


    #############################################################################
    ## Create start.ini.php#########                                           ##
    #############################################################################

    ## (An inactive, commented-out start.ini.php writer was removed here: it contained
    ## database credentials. It never ran; behaviour is unchanged.)

    ## Done with start ini                                                     ##
    #############################################################################

    #############################################################################
    ## Create output table                                                     ##
    ## Download table: drop internal columns, contrast_N_ prefixes and lg2_avg_* columns
    df.output <- df.data
    df.output$row_names <- NULL
    df.output$row_id <- NULL
    df.output$for_GSEA_gene_chip <- NULL
    df.output$entrezgene <- NULL
    df.output$associated_gene_name <- NULL
    df.output$cluster_order <- NULL
    df.output$cluster_id <- NULL
    names(df.output) <- gsub("contrast_1_", "", names(df.output))
    names(df.output) <- gsub("contrast_2_", "", names(df.output))
    names(df.output) <- gsub("contrast_3_", "", names(df.output))
    names(df.output) <- gsub("contrast_4_", "", names(df.output))
    names(df.output) <- gsub("contrast_5_", "", names(df.output))
    names(df.output) <- gsub("contrast_6_", "", names(df.output))
    names(df.output) <- gsub("contrast_7_", "", names(df.output))
    names(df.output) <- gsub("contrast_8_", "", names(df.output))
    names(df.output) <- gsub("contrast_9_", "", names(df.output))
    names(df.output) <- gsub("contrast_x_", "", names(df.output))
    names(df.output) <- gsub("contrast_X_", "", names(df.output))

    pos <- grep("lg2_avg", names(df.output))
    if (length(pos) > 0) {
        df.output <- df.output[, -pos]
    }
    df.output <- unique(df.output)
    ## Done creating output table                                              ##
    #############################################################################

    ## Check if outputs folder needs to be made ##
    if (length(grep("outputs/", download_result_table)) > 0) {
        if (!dir.exists("outputs")) {
            dir.create("outputs")
        }
    }

    if (createOutputFile) {
        write.table(
            df.output, paste0(
                download_result_table,
                ".txt"
            ),
            row.names = FALSE,
            sep = "\t"
        )
    }

    print(
        paste0(
            "Convert ",
            paste0(
                download_result_table,
                ".txt"
            ),
            " to .xlsx."
        )
    )


    #############################################################################
    ## Create layout.ini.php                                                   ##

    ## All cat() output below goes to layout.ini.php until sink() at the end; an error in between leaves the sink open
    sink(file = "layout.ini.php")
    cat("<?php")
    cat("\n")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("#Basic Parameters                    #")
    cat("\n")
    cat("######################################")
    cat("\n")

    cat("######################################")
    cat("\n")
    cat("##Set pwd                           ##")
    cat("\n")
    cat('if (file_exists("distii/dist.txt")){')
    cat("\n")
    cat('    $fh = fopen("distii/dist.txt", "r");')
    cat("\n")
    cat("    $pwd = fgets($fh);")
    cat("\n")
    cat("    fclose($fh);")
    cat("\n")
    cat(paste0('$host ="', localhost, '";'))
    cat("\n")
    cat('} else if (file_exists("../../util/babs_db.php")){')
    cat("\n")
    cat("    require_once('../../util/babs_db.php');")
    cat("\n")
    ## Hard-coded database host (and user below) written into the generated PHP
    cat(paste0('    $host ="clvd0-db-u-t-08.thecrick.test";'))
    cat("\n")
    cat("} else {")
    cat("\n")
    cat('    echo "Error: Database password could not be established.";')
    cat("\n")
    cat("}")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat('$user = "biologic_website";')
    cat("\n")
    cat(paste('$database = "', database, '";', sep = ""))
    cat("\n")
    cat(paste('$lab_id = "', lab_id, '";', sep = ""))
    cat("\n")
    cat("\n")
    cat(paste('$project_id = "', project_id, '";', sep = ""))
    cat("\n")
    cat("\n")
    # Create user array
    ##
    ## Get user array from db ##
    ## Fallback PHP user array; the surrounding database lookup is emitted commented out
    user.array <- "          $user_id_array = array("
    for (i in 1:length(user_ids)) {
        user.array <- paste(user.array, '"', user_ids[i], '", ', sep = "")
    }

    user.array <- substr(user.array, 1, nchar(user.array) - 2)
    user.array <- paste(user.array, ");", sep = "")


    cat("#if (!isset($_SESSION['userArray'])){")
    cat("\n")
    cat('#    $userSQLquery = "SELECT DISTINCT experiment_viewers FROM project_db_table WHERE experiment_id = :project_name";')
    cat("\n")
    cat("#    $userArray = query_db(")
    cat("\n")
    cat("#        $sql_query = $userSQLquery,")
    cat("\n")
    cat("#        $host= $host,")
    cat("\n")
    cat("#        $user= $user,")
    cat("\n")
    cat("#        $pwd= $pwd,")
    cat("\n")
    cat('#        $dbname="reference_categories_db_new",')
    cat("\n")
    cat("#        $bindParam_name_array = array(':project_name'),")
    cat("\n")
    cat("#        $bindParam_value_array = array($project_id)")
    cat("\n")
    cat("#    );")
    cat("\n")
    cat("#\n")
    cat("#      if (!empty($userArray)){")
    cat("\n")
    cat("#         $row = $userArray[0];")
    cat("\n")
    cat("#         extract($row);")
    cat("\n")
    cat('#         $experiment_viewers = trim($experiment_viewers, ";");')
    cat("\n")
    cat('#         $user_id_array = explode(";", $experiment_viewers);')
    cat("\n")
    cat("#      } else {")
    cat("\n")
    cat(user.array)
    cat("\n")
    cat("\n")
    cat("#      }")
    cat("\n")
    cat("#}")
    cat("\n")
    cat("\n")
    cat("\n")
    ##


    cat(paste('$labname="', labname, '";', sep = ""))
    cat("\n")
    cat(paste('$primary_gene_symbol = "', gene.id.column, '";', sep = ""))
    cat("\n")
    if (gene.id.column == "hgnc_symbol") {
        cat(paste('$ensembl_id = "ENSG";', sep = ""))
        cat("\n")
    } else {
        cat(paste('$ensembl_id = "ENSMUSG";', sep = ""))
        cat("\n")
    }
    cat(paste('$ptm_display_column = "', ptm.colum, '";', sep = ""))
    cat("\n")


    if (display.report) {
        cat("#########################################")
        cat("\n")
        cat("## Report                              ##")
        cat("\n")
        cat("#########################################")
        cat("\n")
        cat("$display_report = TRUE;")
        cat("\n")
        cat('$reportDB = "internal_categories";')
        cat("\n")
        cat('$reportTable = "experiment_reports";')
        cat("\n")
    }


    cat("#########################################")
    cat("\n")
    cat("#Search.result.php                      #")
    cat("\n")
    cat("#########################################")
    cat("\n")
    cat(paste('$count_column_chart_x_axis_label = "', count.column.chart.x.axis.label, '";', sep = ""))
    cat("\n")
    cat(paste('$count_column_chart_y_axis_label = "', count.table.sidelabel, '";', sep = ""))
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("#Table settings                      #")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("$narrow = 299;")
    cat("\n")
    cat("$wide = 600;")
    cat("\n")
    all.genes <- sort(unique(df.data[, gene.id.column]))
    all.genes <- all.genes[all.genes != ""]
    all.genes <- paste(all.genes, collapse = "','")
    all.genes <- paste("'", all.genes, "'", sep = "")
    all.genes <- paste('$all_genes = "[', all.genes, ']";', sep = "")
    cat(all.genes)
    cat("\n")
    cat(paste0("$low_highlight=", low_highlight, ";"))
    cat("\n")
    cat(paste0("$high_highlight=", high_highlight, ";"))
    cat("\n")
    cat("$wide = 600;")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("#QC                                  #")
    cat("\n")
    cat("######################################")
    cat("\n")
    if (display.qc) {
        cat("$display_qc = TRUE;")
        cat("\n")
    } else {
        cat("$display_qc = FALSE;")
        cat("\n")
    }
    cat("$wide = 600;")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("#PCA                                  #")
    cat("\n")
    cat("######################################")
    cat("\n")
    if (display.pca) {
        cat("$display_pca = TRUE;")
        cat("\n")
        cat(paste0('$pca_db_table ="', pca.table.name, '";'))
        cat("\n")
    } else {
        cat("$display_pca = FALSE;")
        cat("\n")
    }


    cat("$wide = 600;")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat("#Other Variables                     #")
    cat("\n")
    cat("######################################")
    cat("\n")

    cat('$peptide_view_link = "";')
    cat("\n")
    cat('$display_plate_view = "";')
    cat("\n")
    cat('$display_ptm = "";')
    cat("\n")


    cat("######################################")
    cat("\n")
    cat("#Report                              #")
    cat("\n")
    cat("######################################")
    cat("\n")
    if (display.report) {
        cat("$display_report = TRUE;")
        cat("\n")
    } else {
        cat("$display_report = FALSE;")
        cat("\n")
        cat("\n")
    }

    cat("######################################")
    cat("\n")
    cat("#Data tables                         #")
    cat("\n")
    cat("######################################")
    cat("\n")
    cat(paste('$cat_database = "', reference_categories_db, '";', sep = ""))
    cat("\n")
    cat(paste('$ref_database = "', reference_categories_db, '";', sep = ""))
    cat("\n")

    db <- paste('$rnaseq_db_table = "', rnaseqdbTableName, '";', sep = "")
    cat(db)
    cat("\n")

    cat(paste('$lab_category_table="', lab.categories.table, '";', sep = ""))
    cat("\n")

    cat(paste('$download_result_table = "', download_result_table, '";', sep = ""))
    cat("\n")
    cat(paste('$download_cat_enrichment_table = "', download_cat_enrichment_table, '";', sep = ""))
    cat("\n")
    if (gene.id.column == "mgi_symbol") {
        cat('$taxon_id="10090";')
        cat("\n")
    } else if (gene.id.column == "Dmel_symbol") {
        cat('$taxon_id="7227";')
        cat("\n")
    } else {
        cat('$taxon_id="9606";')
        cat("\n")
    }

    cat("########################################")
    cat("\n")
    cat("#2D plot array                         #")
    cat("\n")
    cat("########################################")
    cat("\n")

    if (is.na(plot.selection.strings[1])) {
        # Create plot selection string

        if (ptm.colum == "") {
            string <- names(df.data)[grep("contrast", names(df.data))]
        } else {
            string <- append(names(df.data[grep("logFC", names(df.data))]), names(df.data[grep("int", names(df.data))]))
        }

        string <- string[string != "logFC_cut_off"]
        ## If present, make contrast_1_logFC and contrast_1_lg10p first entries ##
        posLogFC <- grep("contrast_1_logFC", string)
        posLg10p <- grep("contrast_1_lg10p", string)

        ## NOTE: the two columns are prepended without being removed, so they appear twice
        if ((length(posLogFC) > 0) & (length(posLg10p) > 0)) {
            string <- c(
                string[posLogFC],
                string[posLg10p],
                string
            )
        }

        string <- paste(string, collapse = "','")
        string <- paste("$plot_selection = array('", string, "');", sep = "")
        cat(string)
        cat("\n")
    } else {
        string <- vector(mode = "character", length = 0)
        for (i in 1:length(plot.selection.strings)) {
            string <- append(string, names(df.data)[grep(plot.selection.strings[i], names(df.data))])
        }

        string <- string[string != "logFC_cut_off"]
        ## If present, make contrast_1_logFC and contrast_1_lg10p first entries ##
        posLogFC <- grep("contrast_1_logFC", string)
        posLg10p <- grep("contrast_1_lg10p", string)

        ## NOTE: the two columns are prepended without being removed, so they appear twice
        if ((length(posLogFC) > 0) & (length(posLg10p) > 0)) {
            string <- c(
                string[posLogFC],
                string[posLg10p],
                string
            )
        }

        string <- paste(string, collapse = "','")
        string <- paste("$plot_selection = array('", string, "');", sep = "")
        cat(string)
        cat("\n")
    }

    # Create 2D-scatterplot button
    if (create.2d.scatterplot.button) {
        cat("$create_2d_scatterplot_button=TRUE;")
        cat("\n")
    }

    if (!is.na(plate.view.db.table) & (!is.na(plate.view.column.vec[1]))) {
        cat("########################################")
        cat("\n")
        cat("#Plate View Optons                     #")
        cat("\n")
        cat("########################################")
        cat("\n")
        cat(paste0("$display_plate_view = TRUE ;"))
        cat("\n")
        cat(paste0("$plate_view_db_table ='", plate.view.db.table, "';"))
        cat("\n")

        pv.string <- paste(plate.view.column.vec, collapse = "','")
        pv.string <- paste0("$plate_view_selection = array('", pv.string, "');")
        cat(pv.string)
        cat("\n")
    }

    # Create table.display string
    # The setup below will create a table displaying logFC changes only in the data table
    cat("########################################")
    cat("\n")
    cat("#Table display array                   #")
    cat("\n")
    cat("########################################")
    cat("\n")

    string <- names(df.data)[grep("contrast", names(df.data))]
    string1 <- string[grep("logFC", string)]
    # string2 = string[grep("padj", string)]
    ## Remove LRT padj ##

    # string = append(string1, string2)
    string <- string1

    string <- paste(string, collapse = "','")
    string <- paste("$table_display_columns = array('", string, "');", sep = "")
    cat(string)
    cat("\n")
    cat("$col_name_start = 11;")
    cat("\n")

    cat("########################################")
    cat("\n")
    cat("#Sample order  array                   #")
    cat("\n")
    cat("########################################")
    cat("\n")

    # Make sample array string
    if (sample.order[1] == "") {
        sample.order <- names(df.data[grep("counts", names(df.data))])
    }

    sample.string <- paste(sample.order, collapse = "', '")
    sample.string <- paste("$sample_array = array('", sample.string, "');", sep = "")
    cat(sample.string)
    cat("\n")

    # In this case, I need the follownig pattern A, B, B, B,
    cat("########################################")
    cat("\n")
    cat("#Sample colors                         #")
    cat("\n")
    cat("########################################")
    cat("\n")
    ## NOTE: library() attaches RColorBrewer (not in DESCRIPTION Imports); selcol is unused
    library(RColorBrewer)
    # Make sample_color_string Give each sample group a different color Needs to be of the same length and in the same order as
    # sample.string
    n.samples <- length(sample.order)
    if (count.sample.colors[1] == "" | length(count.sample.colors) != length(sample.order)) {
        selcol <- colorRampPalette(brewer.pal(12, "Set3"))
        selcol2 <- colorRampPalette(brewer.pal(9, "Set1"))
        cols <- selcol2(n.samples)
    } else {
        cols <- count.sample.colors
    }

    col.string <- "$sample_color_array = array('"
    for (i in 1:length(cols)) {
        col.string <- paste(col.string, cols[i], "','", sep = "")
    }

    col.string <- substr(col.string, 1, nchar(col.string) - 2)
    col.string <- paste(col.string, ");", sep = "")

    cat(col.string)
    cat("\n")

    cat("########################################")
    cat("\n")
    cat("#Venn Selection                        #")
    cat("\n")
    cat("########################################")
    cat("\n")
    ## Edited 20170314
    string <- vector(mode = "character", length = 0)
    for (i in 1:length(venn.slider.selector.strings)) {
        string <- append(string, names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))])
    }

    string <- paste(string, collapse = "','")
    string <- paste("$venn_selection = array('", string, "');", sep = "")
    cat(string)
    cat("\n")

    # Venn ranges
    cat(paste('$slider_selection_name = "', slider.selection.name, '";', sep = ""))
    cat("\n")

    # This array defines the overall slider range
    string <- vector(mode = "character", length = 0)
    for (i in 1:length(venn.slider.selector.strings)) {
        string <- append(string, names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))])
    }

    ## padj columns get a fixed 0..1 range; other columns round(min - 1) .. round(max + 1)
    slider.min <- "$venn_slider_min_array = array("
    for (i in 1:length(string)) {
        if (length(grep("padj", string[i])) > 0) {
            slider.min <- paste(
                slider.min,
                0,
                ", ",
                sep = ""
            )
        } else {
            slider.min <- paste(slider.min,
                round(min(as.numeric(df.data[, string[i]]), na.rm = T) - 1),
                ", ",
                sep = ""
            )
        }
    }

    slider.min <- substr(slider.min, 1, nchar(slider.min) - 2)
    slider.min <- paste(slider.min, ");", sep = "")
    cat(slider.min)
    cat("\n")

    slider.max <- "$venn_slider_max_array = array("
    for (i in 1:length(string)) {
        if (length(grep("padj", string[i])) > 0) {
            slider.max <- paste(slider.max,
                1,
                ", ",
                sep = ""
            )
        } else {
            slider.max <- paste(slider.max,
                round(max(as.numeric(df.data[, string[i]]), na.rm = T) + 1),
                ", ",
                sep = ""
            )
        }
    }

    slider.max <- substr(slider.max, 1, nchar(slider.max) - 2)
    slider.max <- paste(slider.max, ");", sep = "")
    cat(slider.max)
    cat("\n")

    # This array defines the default positions of the sliders
    slider.min <- "$default_venn_low_array = array("
    for (i in 1:length(string)) {
        if (length(grep("padj", string[i])) > 0) {
            slider.min <- paste(slider.min,
                0,
                ", ",
                sep = ""
            )
        } else {
            slider.min <- paste(slider.min,
                round(min(as.numeric(df.data[, string[i]]), na.rm = T) - 1),
                ", ",
                sep = ""
            )
        }
    }

    slider.min <- substr(slider.min, 1, nchar(slider.min) - 2)
    slider.min <- paste(slider.min, ");", sep = "")
    cat(slider.min)
    cat("\n")

    slider.max <- "$default_venn_high_array = array("
    for (i in 1:length(string)) {
        if (length(grep("padj", string[i])) > 0) {
            ## Default upper padj slider is 0.05 only for the first selected column
            if (i == 1) {
                sliderValue <- 0.05
            } else {
                sliderValue <- 1
            }
            slider.max <- paste(slider.max,
                sliderValue,
                ", ",
                sep = ""
            )
        } else {
            slider.max <- paste(slider.max,
                round(max(as.numeric(df.data[, string[i]]), na.rm = T) + 1),
                ", ",
                sep = ""
            )
        }
    }

    slider.max <- substr(slider.max, 1, nchar(slider.max) - 2)
    slider.max <- paste(slider.max, ");", sep = "")
    cat(slider.max)
    cat("\n")

    # Make experiment array
    # This array is used for heatmap display
    if (use.logFC.columns.for.heatmap) {
        experiment.string <- names(df.data)[grep("logFC_", names(df.data))]
        experiment.string <- experiment.string[grep("contrast", experiment.string)]
    } else {
        experiment.string <- names(df.data)[grep("lg2_avg_", names(df.data))]
    }

    experiment.string <- paste(experiment.string, collapse = "','")
    experiment.string <- paste("$experiment_array = array('", experiment.string, "');", sep = "")
    cat(experiment.string)
    cat("\n")

    # This sink will be removed and joined with the GSEA parameters in the final version
    # 1 Create environment
    # jsl1 folder
    # dist and distii folders
    ###########################
    # Create display parameters#
    ###########################
    cat("##################")
    cat("\n")
    cat("#Heatmap settings#")
    cat("\n")
    cat("##################")
    cat("\n")
    cat(paste("$upper_heatmap_limit = ", upper_heatmap_limit, ";", sep = ""))
    cat("\n")
    cat(paste("$lower_heatmap_limit = ", lower_heatmap_limit, ";", sep = ""))
    cat("\n")
    cat(paste('$hm_headline = "<h2>', heamap.headline.text, '</h2><br>";', sep = ""))
    cat("\n")
    cat('$heatmap_pointer = "lg2(SILAC Ratio)";')

    cat("\n")
    cat("##################")
    cat("\n")
    cat("#Count table     #")
    cat("\n")
    cat("##################")
    cat("\n")
    cat(paste('$count_table_headline = "', count.table.headline, '";', sep = ""))
    cat("\n")
    cat(paste('$count_table_sidelabel = "', count.table.sidelabel, '";', sep = ""))
    cat("\n")

    # GSEA
    if (!is.na(gsea.cat.lines[1])) {
        for (k in 1:length(gsea.cat.lines)) {
            cat(gsea.cat.lines[k])
            cat("\n")
        }
    } else {
        cat("#################")
        cat("\n")
        cat("#GSEA Parameters#")
        cat("\n")
        cat("#################")
        cat("\n")
        cat("# Not set.")
        cat("\n")
        cat("\n")
    }

    # enriched_categories_table = paste('$enriched_categories_table="',enriched.categories.db.table.name,'";', sep='')
    # cat(enriched_categories_table); cat("\n");
    # cat(paste('$image_link_array = "',image.link.array,'";', sep="")); cat("\n");

    # enriched.cols = paste('$enriched_padj_cols = "',enriched.padj.cols,'";', sep='')
    # cat(enriched.cols); cat("\n");

    # timecourse
    if (!is.na(timecourse.cat.lines[1])) {
        for (k in 1:length(timecourse.cat.lines)) {
            cat(timecourse.cat.lines[k])
            cat("\n")
        }
    } else {
        cat("########################")
        cat("\n")
        cat("# Timecourse Parameters#")
        cat("\n")
        cat("########################")
        cat("\n")
        cat("# Not set.")
        cat("\n")
        cat("\n")
    }


    if (ptm.colum != "") {
        cat("#################")
        cat("\n")
        cat("#Motif array    #")
        cat("\n")
        cat("#################")
        cat("\n")
        string <- "$motif_default_array = array('"
        for (i in 1:nchar(default.sequence)) {
            string <- paste(string, substr(default.sequence, i, i), "','", sep = "")
        }
        string <- substr(string, 1, nchar(string) - 2)
        string <- paste(string, ");", sep = "")
        cat(string)
        cat("\n")
    }

    if (presentation.file != "") {
        cat("##################")
        cat("\n")
        cat("#Presentation    #")
        cat("\n")
        cat("##################")
        cat("\n")
        cat(paste("$download_presentation ='", presentation.file, "';", sep = ""))
        cat("\n")
        cat(paste("$number_of_slides =", number_of_slides, ";", sep = ""))
        cat("\n")
    }

    if (peptide.view.link != "") {
        cat("##########################")
        cat("\n")
        cat("#PeptdideView section    #")
        cat("\n")
        cat("##########################")
        cat("\n")
        cat(paste("$peptide_view_link ='", peptide.view.link, "';", sep = ""))
        cat("\n")
    }

    cat("\n")
    cat("###############################################################################")
    cat("\n")
    cat("## CategoryView parameters                                                   ##")
    cat("\n")
    cat("###############################################################################")
    cat("\n")
    ## The default cat.seletion.table.vec cannot be evaluated (trailing comma in c()); callers must supply it
    cat(paste0("$cat_selection_db = '", cat.seletion.table.vec[1], "';"))
    cat("\n")
    cat(paste0("$cat_selection_db_table = '", cat.seletion.table.vec[2], "';"))
    cat("\n")
    cat("\n")
    cat("?>")
    cat("\n")
    sink()
}
