## End make heatmap                                                          ##
###############################################################################

###############################################################################
## (1) Datatable.to.website.ptm                                              ##
###############################################################################

# df data input
# Requires a logFC mention in the contrast_X_

#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
#'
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
    df.data[is.na(df.data)] <- ""

    # Enable filtering of low count rows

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
    df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))] <- apply(
        df.lg2.row.avg.table[, grep("lg2_avg", names(df.lg2.row.avg.table))],
        2,
        as.numeric
    )

    ## End df.lg2.row.avg.table creation for all rows                        ##

    ###########################################################################
    ## Create heatmap parameters and default selections                      ##

    # Data preprocessing accoring to selection #
    if (heatmap.preprocessing == "lg2") {
        for (i in 1:nrow(df.lg2.row.avg.table)) {
            df.lg2.row.avg.table[i, ] <- log2(df.lg2.row.avg.table[i, ])
        }
    } else if (heatmap.preprocessing == "lg2.row.avg") {
        # Calculate row means
        row_means <- rep(0, nrow(df.lg2.row.avg.table))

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
#' @title createSettingsFile
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
            scriptVec[length(scriptVec)] <- gsub(")),", ")))),", scriptVec[length(scriptVec)])
        }

        scriptVec[length(scriptVec)] <- gsub(",", ")),", scriptVec[length(scriptVec)])

        scriptVec <- c(
            scriptVec,
            "// New End: Timecourse"
        )


        return(scriptVec)
    }

    ## Create timecourse string                                                  ##
    ###############################################################################


    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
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
#' @title sampleToExcludeFromTSdisplay
#' @description This function identifies samples that need to be dropped from a timecoures display
#' @param  Obio An Obio object
#' @param  designTScol timeseries column
#' @export
#'
#'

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

    keepVec <- names(lapply(timepointList, function(x) length(x) >= halfLength))
    timepointList[keepVec]


    ## Step 2
    ## Identify incomplete timeseries and remove those timepoints

    ## Get all timepoints across all lists ##
    allTimepoints <- sort(unique(unlist(timepointList)))

    ## Identify timepoints that are not present in all lists ##
    missing <- as.vector(NULL, mode = "numeric")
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
#' @title createSettingsJSON
#'
#' @description Method description
#' @param samplesToExcludeFromTSdisplay Sample names, as presented in dfDesign$sample.id, that are to be excluded from the timeseries display.
#' @keywords TBD
#' @export
#' @import jsonlite
#'
#'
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
        if (!is.null(samplesToExcludeFromTSdisplay)) {
            samplesToExcludeFromTSdisplay <- samplesToExcludeFromTSdisplay[samplesToExcludeFromTSdisplay %in% dfDesign$sample.id]
            if (length(samplesToExcludeFromTSdisplay) > 0) {
                dfDesign <- dfDesign[!(dfDesign$sample.id %in% samplesToExcludeFromTSdisplay), ]
            }
        }
        ## Add dataseries timepoint column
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

    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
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
    json <- jsonlite::toJSON(jsonList, pretty = TRUE, auto_unbox = TRUE)
    return(json)
}

## End: createSettingsFile()                                                 ##
###############################################################################

###############################################################################
##                                                                           ##
###############################################################################
##
#' @title createSeuratSettingsFile
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
    if (sample.order[1] == "" | is.na(sample.order[1])) {
        sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
    }

    if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])) {
        count.sample.colors <- rainbow(length(sample.order))
    }

    if (sample.names[1] == "" | is.na(sample.names[1])) {
        sample.names <- gsub("norm_counts_", "", sample.order)
        sample.names <- gsub("__", "_", sample.names)
    }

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
#' @title create.website.parameters
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
      "cat_selection_default",
  ),
  localhost = "localhost",
  createOutputFile = TRUE
) {
    #############################################################################
    ## Create login.ini.php                                                    ##
    #############################################################################

    setwd(webSiteDir)
    dirExist <- length(grep(paste0("^", project_id, "$"), list.files()))

    if (dirExist == 0) {
        dir.create(paste(webSiteDir, project_id, sep = ""))
    }

    ## Create outputs ##
    setwd(paste(webSiteDir, project_id, sep = ""))
    dirExist <- length(grep("outputs", list.files()))

    if (dirExist == 0) {
        dir.create(paste(webSiteDir, project_id, "/outputs", sep = ""))
    }


    #############################################################################
    ## Create start.ini.php#########                                           ##
    #############################################################################

    # sink(file = "start.ini.php")
    # cat('<?php');cat("\n"); cat("\n");
    # cat(paste0('$host ="',localhost,'";'));cat("\n");
    # cat('$user = "logincheck";');cat("\n");
    # cat('$pwd = "O2ktmuTHqx7V";');cat("\n");
    # cat('$location = "search.result.php";');cat("\n");
    # cat(paste('$lab_id = "', lab_id,'";', sep=""));cat("\n");
    # cat(paste('$project_id = "', project_id,'";', sep=""));cat("\n");
    # #Create user array
    # user.array = '$user_id_array = array('
    # for (i in 1:length(user_ids)){
    #   user.array = paste(user.array, '"',user_ids[i], '", ', sep="")
    # }
    #
    # user.array = substr(user.array, 1, nchar(user.array)-2)
    # user.array = paste(user.array, ');', sep="")
    # cat(user.array);cat("\n"); cat("\n");
    # cat('?>');cat("\n"); cat("\n");
    # sink()

    ## Done with start ini                                                     ##
    #############################################################################

    #############################################################################
    ## Create output table                                                     ##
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
    cat(paste0("$cat_selection_db = '", cat.seletion.table.vec[1], "';"))
    cat("\n")
    cat(paste0("$cat_selection_db_table = '", cat.seletion.table.vec[2], "';"))
    cat("\n")
    cat("\n")
    cat("?>")
    cat("\n")
    sink()
}
