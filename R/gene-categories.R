# End of function


###############################################################################
# (9A) create.GSEA.rnk.files                                                  #
###############################################################################
# Create rnk files for all logFC comparisons
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
create.gsea.rnk.files <- function(
  localWorkDir,
  df.dataTable,
  GSEA.colum.type = "stat",
  gene.symbol.column.name = "hgnc_symbol",
  medianCollapse = TRUE,
  GSEADir = NULL
) {
    # setwd(localWorkDir)
    # Create GSEA directory
    if (is.null(GSEADir)) {
        GSEADir <- paste(localWorkDir, "GSEA/", sep = "")
    }

    if (!dir.exists(GSEADir)) {
        dir.create(GSEADir)
    }

    # Get Stat columns from the table
    # setwd(GSEADir)

    ## Create rnk files ##
    stat.samples <- names(df.dataTable)[grep(GSEA.colum.type, names(df.dataTable))]

    for (i in 1:length(stat.samples)) {
        df.rnk <- unique(df.dataTable[, c(gene.symbol.column.name, stat.samples[i])])
        df.rnk <- df.rnk[order(df.rnk[, stat.samples[i]]), ]
        names(df.rnk) <- c(gene.symbol.column.name, GSEA.colum.type)
        df.rnk <- na.omit(df.rnk)
        stat.col.name <-
            names(df.rnk)[grep(GSEA.colum.type, names(df.rnk))]
        df.rnk <- df.rnk[df.rnk[, stat.col.name] != "", ]
        df.rnk <- df.rnk[df.rnk[, gene.symbol.column.name] != "", ]
        df.rnk[, GSEA.colum.type] <- as.numeric(df.rnk[, GSEA.colum.type])
        df.rnk <- unique(df.rnk)

        ## Collapse based on gene id ##
        duplicatedIds <- unique(
            df.rnk[
                duplicated(
                    df.rnk[, gene.symbol.column.name]
                ),
                gene.symbol.column.name
            ]
        )

        if (length(duplicatedIds) > 0) {
            for (j in 1:length(duplicatedIds)) {
                value <- median(df.rnk[df.rnk[, gene.symbol.column.name] == duplicatedIds[j], stat.col.name])
                df.rnk[df.rnk[, gene.symbol.column.name] == duplicatedIds[j], stat.col.name] <- value
            }
        }

        df.rnk <- unique(df.rnk)
        ## done collapsing ##

        write.table(
            df.rnk, paste(GSEADir, stat.samples[i], ".rnk", sep = ""),
            row.names = FALSE,
            sep = "\t",
            eol = "\r",
            quote = F
        )
    }

    # The .rnk files currently need to be opened once in excel and saved before they can be processed by the GSEA
    # desktop application

    # GSEA parameters
    # Collapse dataset to gene symbols = FALSE
    # Number of permutations = 1000
    # C2: Min. size 15,

    # Got to GSEA to calculate category enrichments
    # Write result folders to .../GSEA
    # setwd(localWorkDir)
    print(paste0("GSEA .rnk for all contrasts were created in ", GSEADir))
}

## End of function                                                             ##
#################################################################################

################################################################################
# (27) db.cat2gmt()                                                            #
################################################################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
dbcat2gmt <- function(
  df.cat, # As downloaded from reference_categories_db_new database
  gene.id.column = "hgnc_symbol"
) {
    cat.list <- sapply(df.cat[, gene.id.column], function(x) list(x))
    names(cat.list) <- as.vector(df.cat[, "cat_id"])
    cat.list <- lapply(cat.list, function(x) unlist(strsplit(x, ";")))
    cat.list <- lapply(cat.list, function(x) x[x != ""])

    ## Equalize length of all vectors with empty spaces ##
    l2 <- lapply(cat.list, function(x) length(x))
    cat.list <- cat.list[l2 > 0]

    l2 <- lapply(cat.list, function(x) length(x))

    maxVecLength <- max(unlist(l2))
    l2 <- lapply(l2, function(x) maxVecLength - x)
    l2 <- lapply(l2, function(x) rep("", x))
    # library(tidyverse)

    # cat.list <- purrr::map2(cat.list, l2,c)
    # cat.list <- rep("", length(cat.list))
    for (k in 1:length(cat.list)) {
        cat.list[[k]] <- c(cat.list[[k]], l2[[k]])
    }

    ## Add first two columns ##
    df.cat <- df.cat[df.cat$cat_id %in% names(cat.list), ]
    lColName <- sapply(df.cat[, "cat_name"], function(x) list(x))
    lColCom <- sapply(df.cat[, "comments_1"], function(x) list(x))

    # laddCols <- purrr::map2(lColName, lColCom, c)
    laddCols <- list()
    #
    for (k in 1:length(lColName)) {
        laddCols[[k]] <- c(lColName[[k]], lColCom[[k]])
    }

    # cat.list <- purrr::map2(laddCols, cat.list, c)
    for (k in 1:length(cat.list)) {
        cat.list[[k]] <- c(laddCols[[k]], cat.list[[k]])
    }

    df.gmt <- as.data.frame(do.call(rbind, cat.list))


    return(df.gmt)
}

## End function dbcat2gmt()                                                  ##
###############################################################################

################################################################################
# (12) create.gmt.file.from.ref.data.table()                                   #
################################################################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
create.gmt.file.from.ref.data.table <- function(
  host = "www.biologic-db.org",
  port = 6008,
  dbname = "reference_categories_db_new",
  dataTable = "st_lab_categories",
  pwd = "Saturday08",
  user = "boeings",
  gene.id.column = "hgnc_symbol"
) {
    ## Step 1: retrieve database table ##
    library(RMySQL)

    for (i in 1:length(dataTable)) {
        dbDB <- dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = pwd,
            dbname = dbname,
            host = host,
            port = port
        )

        out <- tryCatch(
            {
                df.temp <- dbGetQuery(
                    dbDB,
                    paste("SELECT DISTINCT * FROM ", dataTable[i], sep = "")
                )
            },
            error = function() {
                message("Database error")
                df.temp <- NA
                # Choose a return value in case of error
            }
        )

        dbDisconnect(dbDB)
        if (i == 1) {
            df.res <- df.temp
        } else {
            df.res <- rbind(df.res, df.temp)
        }
    }
    ## Step 2: transform to gmt file ##
    ###############################################################################
    ## Function dbcat2gmt                                                        ##
    ## Example of usage is given in 20170505.procedure.gmt2.median.timecourse.r
    # dbcat2gmt <- function(
    #     df.cat, # As downloaded from reference_categories_db_new database
    #     gene.id.column = "hgnc_symbol"
    # ){
    #     cat.list <- sapply(df.cat[,gene.id.column], function(x) list(x) )
    #     names(cat.list) <- as.vector(df.cat[,"cat_id"])
    #     cat.list <- lapply(cat.list, function(x) unlist(strsplit(x, ";")))
    #     cat.list <- lapply(cat.list, function(x) x[x != ""])
    #
    #     ## Equalize length of all vectors with empty spaces ##
    #     l2 <- lapply(cat.list, function(x) length(x))
    #     cat.list <- cat.list[l2 > 0]
    #
    #     l2 <- lapply(cat.list, function(x) length(x))
    #
    #     maxVecLength <- max(unlist(l2))
    #     l2 <- lapply(l2, function(x) maxVecLength - x)
    #     l2 <- lapply(l2, function(x) rep("", x))
    #     library(tidyverse)
    #
    #     cat.list <- purrr::map2(cat.list, l2,c)
    #
    #     ## Add first two columns ##
    #     df.cat <- df.cat[df.cat$cat_id %in% names(cat.list),]
    #     lColName <- sapply(df.cat[,"cat_name"], function(x) list(x) )
    #     lColCom <- sapply(df.cat[,"comments_1"], function(x) list(x) )
    #
    #     laddCols <- purrr::map2(lColName, lColCom, c)
    #     cat.list <- purrr::map2(laddCols, cat.list, c)
    #
    #     df.gmt <- as.data.frame(do.call(rbind, cat.list))
    #
    #
    #     return(df.gmt)
    # }

    ## End function dbcat2gmt()                                                  ##
    ###############################################################################

    df.gmt <- dbcat2gmt(
        df.cat = df.res,
        gene.id.column = gene.id.column
    )
    df.gmt <- data.frame(df.gmt)
    return(df.gmt)
}

##
## End of function create.gmt.file.from.ref.data.table()                     ##
###############################################################################

###############################################################################
# (9B) create.GSEA.table                                                      #
###############################################################################

## Run GSEA
## java -jar ${ROOTGSEA}/gsea.jar -Xmx512m -cp xtools.gsea.GseaPreranked -gmx /camp/stp/babs/working/boeings/Projects/reference_data/GSEA.gmt.files/20160508.rna.seq.txn.analysis.gmt -norm meandiv -nperm 1000 -rnk /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA/contrast_1_logFC_IFNARLA_vs_WTLA30.rnk -scoring_scheme weighted -rpt_label contrast_1_rnaSeqTxnAnalysis -create_svgs false -make_sets true -plot_top_x 100 -rnd_seed timestamp -set_max 500 -set_min 15 -zip_report false -out /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA -gui false

## This appears to work ##
# java -Xmx2512m -cp /camp/stp/babs/working/boeings/Projects/software/gsea-3.0.jar xtools.gsea.GseaPreranked -gmx /camp/stp/babs/working/boeings/Projects/reference_data/GSEA.gmt.files/20160508.rna.seq.txn.analysis.gmt -rnk /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA/contrast_1_logFC_IFNARLA_vs_WTLA30.rnk -rpt_label contrast_1_rnaSeqTxnTest -out /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA -collapse false -mode Max_probe -norm meandiv -nperm 1000 -scoring_scheme classic -include_only_symbols true -make_sets true -plot_top_x 100 -rnd_seed timestamp -set_max 2500 -set_min 10 -zip_report false -gui false

# module load Java/1.8.0_131
# cat('      sbatch --time=12:00:00 --wrap "java -jar ${EBROOTPICARD}/picard.jar AddOrReplaceReadGroups \\'); cat('\n');
# cat(sbatch --time=12:00:00 --wrap "java -Xmx2512m -cp /camp/stp/babs/working/boeings/Projects/software/gsea-3.0.jar xtools.gsea.GseaPreranked -gmx /camp/stp/babs/working/boeings/Projects/reference_data/GSEA.gmt.files/20160508.rna.seq.txn.analysis.gmt -rnk /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA/contrast_1_logFC_IFNARLA_vs_WTLA30.rnk -rpt_label contrast_1_rnaSeqTxnTest -out /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA -collapse false -mode Max_probe -norm meandiv -nperm 1000 -scoring_scheme classic -include_only_symbols true -make_sets true -plot_top_x 100 -rnd_seed timestamp -set_max 2500 -set_min 10 -zip_report false -gui false'" --job-name="job" -c 1 --mem-per-cpu=7000 -o gsea.slurm >> commands.txt'); cat('\n');
# sbatch --time=12:00:00 --wrap "java -Xmx7000m -cp /camp/stp/babs/working/boeings/Projects/software/gsea-3.0.jar xtools.gsea.GseaPreranked -gmx /camp/stp/babs/working/boeings/Projects/reference_data/GSEA.gmt.files/20160508.rna.seq.txn.analysis.gmt -rnk /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA/contrast_1_logFC_IFNARLA_vs_WTLA30.rnk -rpt_label contrast_1_rnaSeqTxnTest -out /camp/stp/babs/working/boeings/Projects/126_SL_MP_RNA_seq_macrophage_stimulation_timecourse/workdir/GSEA -collapse false -mode Max_probe -norm meandiv -nperm 1000 -scoring_scheme classic -include_only_symbols true -make_sets true -plot_top_x 100 -rnd_seed timestamp -set_max 2500 -set_min 10 -zip_report false -gui false" --job-name='job' -c 1 --mem-per-cpu=7000 -o gsea.slurm >> commands.txt

## end of working
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
create.GSEA.table <- function(
  GSEADir,
  logFC.column.name = "logFC",
  host = "www.biologic-db.org",
  refdbname = "reference_categories_db_new",
  refDBTableName = paste0(project.code, "_VTL_ES_enriched_categories_table"),
  db.user = db.user,
  db.password = db.pwd,
  tables = tables,
  df.dataTable,
  outputDir = "", # this should be set to projectDir/outputs
  project.code = "p001"
) {
    #####################################################################
    # Function#
    #####################################################################
    compile.gsea.results <- function(folder.name) {
        cwd <- getwd()
        setwd(folder.name)
        result.xls.list <- list.files()[grep("gsea_report", list.files())]
        result.xls.list <- result.xls.list[grep(".xls", result.xls.list)]
        df.res1 <- read.delim(result.xls.list[1], header = TRUE, sep = "\t", stringsAsFactors = FALSE)
        df.res2 <- read.delim(result.xls.list[2], header = TRUE, sep = "\t", stringsAsFactors = FALSE)
        df.res <- rbind(df.res1, df.res2)
        setwd(cwd)
        return(df.res)
    }
    # End of function

    # Collate GSEA output files
    setwd(GSEADir)
    folder.list <- list.files()[(grep("Gsea", list.files()))]
    if (length(grep("error", folder.list)) > 0) {
        folder.list <- folder.list[-grep("error", folder.list)]
    }
    samples <- unique(substr(folder.list, 1, 10))
    logFC.samples <- names(df.dataTable)[grep(logFC.column.name, names(df.dataTable))]

    for (j in 1:length(samples)) {
        setwd(GSEADir)
        folder.list <- list.files()[(grep("Gsea", list.files()))]
        folder.list <- folder.list[grep(samples[j], folder.list)]
        if (length(grep("error", folder.list)) > 1) {
            folder.list <- folder.list[-grep("error", folder.list)]
        }

        for (i in 1:length(folder.list)) {
            name <- paste("cat.results", samples[j], sep = "_")
            name.all <- paste("all.cat.results", samples[j], sep = "_")
            assign(name, compile.gsea.results(folder.name = folder.list[i]))
            assign(name, get(name)[, c("NAME", "FDR.q.val", "NES")])
            if (i == 1) {
                assign(name.all, get(name))
            } else {
                assign(name.all, rbind(get(name.all), get(name)))
            }
        }
        assign(name.all, get(name.all)[get(name.all)$FDR.q.val <= 0.05, ])

        if (j == 1) {
            all.samples.vector <- name.all

            enriched.categories <- get(name.all)
            names(enriched.categories)[which(names(enriched.categories) == "FDR.q.val")] <- paste("padj_", substr(logFC.samples[j], 18, 50), sep = "")
            names(enriched.categories)[which(names(enriched.categories) == "NES")] <- paste("NES_", substr(logFC.samples[j], 18, 50), sep = "")
        } else {
            all.samples.vector <- append(all.samples.vector, name.all)
            enriched.categories <- merge(enriched.categories, get(name.all), by.x = "NAME", by.y = "NAME", all = TRUE)
            enriched.categories[is.na(enriched.categories)] <- "1"
            names(enriched.categories)[which(names(enriched.categories) == "FDR.q.val")] <- paste("padj_", substr(logFC.samples[j], 18, 50), sep = "")
            names(enriched.categories)[which(names(enriched.categories) == "NES")] <- paste("NES_", substr(logFC.samples[j], 18, 50), sep = "")
        }
    }

    #######################################################################
    # Now, get all image files and compile in one folder via a shell script#
    #######################################################################
    shellFileVec <- as.vector(NULL, mode = "character")
    gseaScriptVec <- c("#!/bin/sh", "\n")
    gseaTrVec <- as.vector(NULL, mode = "character")
    gseaShVec <- as.vector(NULL, mode = "character")

    for (j in 1:length(samples)) {
        setwd(GSEADir)
        folder.list <- list.files()[(grep("Gsea", list.files()))]
        folder.list <- folder.list[grep(samples[j], folder.list)]
        if (length(grep("error", folder.list)) > 1) {
            folder.list <- folder.list[-grep("error", folder.list)]
        }


        for (i in 1:length(folder.list)) {
            cwd <- getwd()
            setwd(folder.list[i])
            temp.file.list <- list.files()[grep("enplot", list.files())]
            temp.path.list <- paste(folder.list[i], temp.file.list, sep = "/")
            temp.target.file <- paste("enrichment_plots", samples[j], temp.file.list, sep = "/")
            temp.contrast <- rep(samples[j], length(temp.file.list))

            if (i == 1) {
                full.file.list <- temp.file.list
                full.path.list <- temp.path.list
                full.target.list <- temp.target.file
                contrast.list <- temp.contrast
            } else {
                full.file.list <- append(full.file.list, temp.file.list)
                full.path.list <- append(full.path.list, temp.path.list)
                full.target.list <- append(full.target.list, temp.target.file)
                contrast.list <- append(contrast.list, temp.contrast)
            }
            setwd(cwd)
        }

        cat_names <- sapply(full.file.list, function(x) unlist(strsplit(x, "_")))
        cat_names <- sapply(cat_names, function(x) paste(x[3:length(x) - 1], collapse = "_"))

        ## Escape all ( and ) in full path list
        full.path.list <- gsub("\\(", "\\\\\\(", full.path.list)
        full.path.list <- gsub("\\)", "\\\\\\)", full.path.list)

        full.path.list <- gsub("\\&", "\\\\\\&", full.path.list)
        full.path.list <- gsub("\\;", "\\\\\\;", full.path.list)

        full.path.list <- gsub("\\'", "\\\\\\'", full.path.list)

        df.files <- data.frame(full.file.list, full.path.list, cat_names, full.target.list, contrast.list)


        # Create shell script to transfer all png.files
        # Destinatin folder GSEA/enrichment_plots

        setwd(GSEADir)
        gseaShVec <- c(
            gseaTrVec,
            paste0(
                "sh ",
                samples[j],
                ".file.transfer.sh"
            )
        )

        # gseaShVec <- c(
        #     gseaShVec,
        #     paste0(
        #         "sh conv.",
        #         samples[j],
        #         ".file.transfer.sh"
        #     )
        # )

        # print(paste0("If you create the shell script on a windows machine, remove end of line character with the command: \\n",
        #             " tr -d '\r' <",paste(samples[j], ".file.transfer.sh", sep=""),"> conv.",
        #             paste(samples[j], ".file.transfer.sh", sep="")))

        ## List all transfer scripts ##
        shellFileVec <- c(
            shellFileVec,
            # paste0(
            #     "tr -d '\\\r' <",
            #     paste(
            #         samples[j],
            #         ".file.transfer.sh",
            #         sep=""
            #     ),
            #     "> conv.",
            #     paste(
            #         samples[j],
            #         ".file.transfer.sh",
            #         sep="")
            # ),
            # "",
            paste0(
                "sh ",
                paste(
                    #    "conv.",
                    samples[j],
                    ".file.transfer.sh",
                    sep = ""
                )
            ),
            ""
        )


        ## Make individual shell script ##
        sink(file = paste(samples[j], ".file.transfer.sh", sep = ""))

        cat("mkdir -p enrichment_plots")
        cat("\n")


        cat(paste("mkdir enrichment_plots/", samples[j], sep = ""))
        cat("\n")
        if (j == 1) {
            image.link.array <- paste0(samples[j], "_image_link", sep = "")
        } else {
            image.link.array <- append(image.link.array, paste0(samples[j], "_image_link", sep = ""))
        }

        for (i in 1:length(full.path.list)) {
            cmd <- paste("cp ", full.path.list[i], " ./enrichment_plots/", samples[j], sep = "")

            # Escape all $ and ( and ) in file names

            cat(cmd)
            cat("\n")
        }

        sink()
        if (j == 1) {
            df.all.files <- df.files
        } else {
            df.all.files <- rbind(df.all.files, df.files)
        }
    }

    ## Create masterscript ##
    setwd(GSEADir)
    sink("GSEAmasterscript.sh")
    for (a in 1:length(shellFileVec)) {
        cat(shellFileVec[a])
        cat("\n")
    }
    sink()

    print(
        paste0(
            "If you create the shell script on a windows machine, remove end of line character with the command: \\n",
            " tr -d '\r' <GSEAmasterscript.sh> conv.GSEAmasterscript.sh"
        )
    )

    sink("GSEAplotfileTransfer.sh")
    cat("#!/bin/sh")
    cat("\n")

    # for (a in 1:length(gseaTrVec)){
    #    cat(gseaTrVec[a]); cat("\n");
    # }

    # cat("\n");
    cat("#Copying files")
    cat("\n")

    for (a in 1:length(gseaShVec)) {
        cat(gseaShVec[a])
        cat("\n")
    }

    sink()

    print(
        paste0(
            "If you create the shell script on a windows machine, remove end of line character with the command: \\n",
            " tr -d '\r' <GSEAmasterscript.sh> conv.GSEAmasterscript.sh"
        )
    )
    print(
        paste0(
            "If you create the shell script on a windows machine, remove end of line character with the command: \\n",
            " tr -d '\r' <GSEAplotfileTransfer.sh> conv.GSEAplotfileTransfer.sh"
        )
    )


    #####################
    # Upload to database##
    #####################
    # Create database table
    # List of enriched categories: FDR <= 0.25 all.cat.results
    # merge all.cat.results$NAME to db_table_cat_name (1:1 match)

    library(RMySQL)


    # tables = tables[grep("mysigdb", tables)]

    # Get all categories from all tables
    for (i in 1:length(tables)) {
        temp.cat.list <- import.db.table.from.db(
            host = host,
            port = port,
            dbname = refdbname,
            dbtable = tables[i],
            password = db.pwd,
            user = db.user
        )

        temp.cat.list <- unique(
            temp.cat.list[
                ,
                c(
                    "cat_id",
                    "cat_name",
                    "cat_type",
                    "data_source",
                    "comments_1",
                    "comments_2",
                    "cat_item_size"
                )
            ]
        )


        if (length(grep("mysigdb", tables[i])) == 0) {
            temp.cat.list$comments_2 <- ""
            temp.cat.list$cat_name <- toupper(temp.cat.list$cat_name)
            temp.cat.list$cat_name <- gsub(" ", "_", temp.cat.list$cat_name)
            temp.cat.list$cat_name <- gsub("'", "", temp.cat.list$cat_name)
        }

        if (i == 1) {
            full.cat.list <- temp.cat.list
        } else {
            full.cat.list <- rbind(full.cat.list, temp.cat.list)
        }
    }


    # Merge with result list
    enriched.categories <- unique(merge(enriched.categories, full.cat.list, by.x = "NAME", by.y = "cat_name"))


    df.all.files <- df.all.files[c("cat_names", "full.file.list", "contrast.list", "full.target.list")]
    names(df.all.files) <- c("cat_names", "full.file.list", "contrast", "image_link")
    df.all.files$cat_names <- sapply(df.all.files$cat_names, function(x) gsub("V_", "V$", x))

    for (j in 1:length(samples)) {
        df.temp <- df.all.files[df.all.files$contrast == samples[j], ]
        df.temp <- df.temp[, c("cat_names", "image_link")]
        names(df.temp) <- c("cat_names", paste(samples[j], "_image_link", sep = ""))
        enriched.categories <- unique(merge(enriched.categories, df.temp, by.x = "NAME", by.y = "cat_names", all = TRUE))
        write.table(enriched.categories, "temp.file.txt", row.names = FALSE, sep = "\t")
        enriched.categories <- read.delim("temp.file.txt", header = TRUE, sep = "\t", stringsAsFactors = FALSE)
        enriched.categories[is.na(enriched.categories)] <- ""
    }


    setwd(GSEADir)
    if (dir.exists(outputDir)) {
        setwd(outputDir)
    } else if (outputDir != "") {
        dir.create(outputDir)
        if (dir.exists(outputDir)) {
            setwd(outputDir)
        }
    }


    write.table(enriched.categories, paste0(project.code, ".enriched.categories.txt"), row.names = FALSE, sep = "\t")
    df1 <- read.delim(paste0(project.code, ".enriched.categories.txt"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    df1[is.na(df1)] <- ""
    df1[["enrichment_type"]] <- "GSEA"
    names(df1)[grep("NAME", names(df1))] <- "cat_name"

    # names(df1)[grep("FDR.q.val", names(df1))] = "FDR_q_val"
    df1 <- df1[df1$cat_id != "", ]
    write.table(df1, paste0(project.code, ".enriched.categories.txt"), row.names = FALSE, sep = "\t")

    # df1[df1$FDR_q_val == 0, "FDR_q_val"] = 0.0001

    df.enriched <- df1

    # Upload to database

    ##############################################
    # Create score column for ordering columns
    ##############################################
    padj.cols <- names(df.enriched)[grep("padj", names(df.enriched))]
    if (length(padj.cols) > 0) {
        df.enriched[["gsea_display_score"]] <- as.numeric(df.enriched[, padj.cols[1]])
        if (length(padj.cols) > 1) {
            for (l in 2:length(padj.cols)) {
                df.enriched[, "gsea_display_score"] <- as.numeric(df.enriched[, "gsea_display_score"]) + as.numeric(df.enriched[, padj.cols[l]])
            }
        }
    }

    df.enriched[["row_names"]] <- 1:nrow(df.enriched)

    image.link.vector <- names(df.enriched)[grep("image_link", names(df.enriched))]
    padj.vector <- names(df.enriched)[grep("padj", names(df.enriched))]
    NES.vector <- names(df.enriched)[grep("NES", names(df.enriched))]

    df.enriched <- unique(df.enriched)

    upload.datatable.to.database(
        host = host,
        port = port,
        user = db.user,
        password = db.pwd,
        prim.data.db = "enriched_categories",
        dbTableName = refDBTableName,
        df.data = df.enriched,
        db.col.parameter.list = list(
            "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("cat_name", "comments_1", "comments_2", image.link.vector),
            "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("cat_id", "cat_type", "data_source"),
            "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("enrichment_type"),
            "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
            "INT(5) NULL DEFAULT NULL" = c("cat_item_size"),
            "DECIMAL(6,3) NULL DEFAULT NULL" = c("gsea_display_score", NES.vector),
            "DECIMAL(9,8) NULL DEFAULT NULL" = padj.vector
        ),
        increment = 5000,
        new.table = TRUE,
        first.row.name.index = 1
    )


    # End upload to database

    # Create vector with parameters for ini file
    ###############################################################################
    # The section below needs to relocate to create.parameters                    #
    ###############################################################################
    ###########################
    # Create display parameters#
    ###########################
    gsea.cat.lines <- "#################"
    gsea.cat.lines <- append(gsea.cat.lines, "#GSEA Parameters#")
    gsea.cat.lines <- append(gsea.cat.lines, "#################")
    gsea.cat.lines <- append(gsea.cat.lines, paste('$enriched_categories_table="', refDBTableName, '";', sep = ""))
    enriched.cols <- paste(NES.vector, collapse = "','")
    enriched.cols <- paste("$enriched_padj_cols = array('", enriched.cols, "');", sep = "")
    gsea.cat.lines <- append(gsea.cat.lines, enriched.cols)
    image.link.array <- paste(image.link.array, collapse = "', '")
    image.link.array <- paste0("$image_link_array = array('", image.link.array, "');")
    gsea.cat.lines <- append(gsea.cat.lines, image.link.array)
    return(gsea.cat.lines)
}


##
###############################################################################

##                                                                           ##
###############################################################################

###############################################################################
## (20) Function add2labCatSelectionDBtable()                                ##
##                                                                           ##
#' @title add2labCatSelectionDBtable
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
add2labCatSelectionDBtable <- function(
  df.ref = "reference table",
  cat_group_name = "Tybulewicz lab",
  reference.gene.vector = "reference gene vector",
  ref.gene.vec.id = "hgnc_symbol",
  cat_views = NA
) {
    sel.vec <- c(
        "cat_name",
        "cat_id",
        "hgnc_symbol",
        "mgi_symbol",
        "cat_item_size",
        "comments_1"
    )

    df.ref <- unique(df.ref[, sel.vec])
    df.ref[["cat_group"]] <- cat_group_name
    df.ref[["cat_count"]] <- 0
    df.ref[["cat_weight"]] <- 0
    df.ref[["cat_views"]] <- 0

    for (i in 1:nrow(df.ref)) {
        gene.vector <- df.ref[i, ref.gene.vec.id]
        gene.vector <- unlist(strsplit(gene.vector, ";"))

        ## Remove numeric values if present e.g. gene_name(1.0)
        gene.vector <- sapply(gene.vector, function(x) unlist(strsplit(x, "\\("))[1])
        gene.vector <- as.vector(na.omit(gene.vector))
        gene.vector <- gene.vector[gene.vector != ""]
        a <- sum(relevant.genes %in% gene.vector)
        b <- sum(toupper(relevant.genes) %in% gene.vector)
        if (a >= b) {
            df.ref[i, "cat_count"] <- a
        } else {
            df.ref[i, "cat_count"] <- b
        }
    }
    if (i %% 100 == 0) {
        print(cat(i))
    }

    df.ref[df.ref$cat_item_size > 0, "cat_weight"] <- round(
        df.ref[df.ref$cat_item_size > 0, "cat_count"] /
            df.ref[df.ref$cat_item_size > 0, "cat_item_size"],
        2
    )

    df.ref$hgnc_symbol <- NULL
    df.ref$mgi_symbol <- NULL
    return(df.ref)
}

## For ERA downloads use: For example, the files submitted in the SRA Submission ERA007448 are available at: ftp://ftp.sra.ebi.ac.uk/vol1/ERA007/ERA007448/


## End of function: createSRAdownloadScript()                                ##
###############################################################################

###############################################################################
# (9C) Create timecourse cat lines                                            #
###############################################################################
#' @title create.timecourse.cat.lines
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
create.timecourse.cat.lines <- function(
  df.design,
  display.median.string = "calculate_median"
  # alternative for display.median.string example norm_counts_sample_X_avg > "_avg" Don't forget the underscore.
) {
    # For the time series, the design file needs to contain the following colums
    # To create the datasets vector: a >>dataseries<< column
    # To assign data series colors >>dataseries_color<<
    # To create the timepoint sample name vectors a  >>sample.group<<
    # To create the timepoint sample replicate name vectors a  >>sample.id<<
    # To create the timepoint array an >>timepoint<< column (integers/double (hours, minutes, days))

    df.design.select <- unique(df.design[, c("dataseries", "dataseries_color", "sample.group", "sample.id", "timepoint")])
    df.design.select <- df.design.select[order(
        df.design.select$timepoint,
        df.design.select$dataseries,
        df.design.select$sample.id,
        df.design.select$sample.group
    ), ]

    timecourse.cat.lines <- "#########################"
    timecourse.cat.lines <- append(timecourse.cat.lines, "# Timecourse Parameters #")
    timecourse.cat.lines <- append(timecourse.cat.lines, "#########################")

    # Add Dataseries description
    add <- paste(unique(df.design.select$dataseries), collapse = "', '")
    add <- paste0("$datasets= array('", add, "');")
    timecourse.cat.lines <- append(timecourse.cat.lines, add)

    # Add dataset_colors
    add <- paste(unique(df.design.select$dataseries_color), collapse = "', '")
    add <- paste0("$dataset_colors = array('", add, "');")
    timecourse.cat.lines <- append(timecourse.cat.lines, add)

    # Create timepoint array
    add <- paste(unique(df.design.select$timepoint), collapse = ",")
    add <- paste0("$timepoint_array = array(", add, ");")
    timecourse.cat.lines <- append(timecourse.cat.lines, add)

    # Create sample arrays for each dataseries
    dataseries <- unique(df.design.select$dataseries)
    for (k in 1:length(dataseries)) {
        add <- paste0("# Dataseries: ", dataseries[k])
        timecourse.cat.lines <- append(timecourse.cat.lines, add)
        add <- paste0("$", dataseries[k], " = array('")
        s.groups <- unique(df.design.select[df.design.select$dataseries == dataseries[k], "sample.group"])
        add.groups <- paste(s.groups, collapse = "','")
        add <- paste0(add, add.groups, "');")
        timecourse.cat.lines <- append(timecourse.cat.lines, add)
        # Add sample names (norm counts + sample.id)
        for (l in 1:length(s.groups)) {
            string <- paste0("$", s.groups[l], " = array('")
            s.ids <- unique(df.design.select[df.design.select$sample.group == s.groups[l], "sample.id"])
            s.ids <- paste0("norm_counts_", s.ids)
            s.ids <- paste(s.ids, collapse = "', '")
            string <- paste0(string, s.ids, "');")
            timecourse.cat.lines <- append(timecourse.cat.lines, string)
        }
    }

    # Display median parameter
    string <- paste0("$display_median = '", display.median.string, "';")
    timecourse.cat.lines <- append(timecourse.cat.lines, string)
    timecourse.cat.lines <- append(timecourse.cat.lines, "# End timecourse parameters #")
    return(timecourse.cat.lines)
}


## End of function                                                           ##
###############################################################################

###############################################################################
## (18) Retrieve gene category from db                                       ##
###############################################################################
#' @title retrieve.gene.category.from.db
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
retrieve.gene.category.from.db <- function(
  cat_id = "mysigdb_c5_MF__127",
  dbname = "reference_categories_db_new",
  user = "boeings",
  password = "",
  host = "www.biologic-db.org",
  port = 6008,
  gene.symbol = "mgi_symbol",
  print.cat.name = TRUE
) {
    library(RMySQL)

    table <- unlist(
        strsplit(
            cat_id, "__"
        )
    )[1]

    ## Query category name ##
    drv <- RMySQL::MySQL()

    sql.query <- paste0(
        "SELECT cat_id, cat_name from ",
        table,
        " WHERE cat_id = '",
        cat_id, "'"
    )

    dbDB <- dbConnect(
        drv      = RMySQL::MySQL(),
        user     = user,
        password = password,
        host     = host,
        port     = port,
        dbname   = dbname
    )

    cat.vec <- dbGetQuery(
        dbDB,
        sql.query
    )

    dbDisconnect(dbDB)

    if (print.cat.name) {
        print(
            paste(
                "Retrieved category: ",
                paste0(
                    cat.vec$cat_name,
                    collapse = ", "
                )
            )
        )

        print(
            paste(
                "Retrieved category ID: ",
                paste0(
                    cat.vec$cat_id,
                    collapse = ", "
                )
            )
        )
    }


    ## Query genes ##
    sql.query <- paste0(
        "SELECT ",
        gene.symbol,
        " from ",
        table,
        " WHERE cat_id = '",
        cat_id, "'"
    )

    dbDB <- dbConnect(
        drv      = RMySQL::MySQL(),
        user     = user,
        password = password,
        host     = host,
        port     = port,
        dbname   = dbname
    )

    cat.vec <- dbGetQuery(
        dbDB,
        sql.query
    )[, gene.symbol]

    dbDisconnect(dbDB)

    cat.vec <- unlist(
        strsplit(
            cat.vec,
            ";"
        )
    )
    cat.vec <- cat.vec[!is.na(cat.vec)]
    cat.vec <- cat.vec[cat.vec != ""]
    cat.vec <- as.vector(unique(cat.vec))
    return(cat.vec)
}

## End of function                                                           ##
###############################################################################

######################################################
# (11) add.category.to.lab.reference.table.hs        #
######################################################


###############################################################################
## Function update                                                           ##
#' @title add.category.to.lab.reference.table.hs
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
add.category.to.lab.reference.table.hs <- function(
  host = "www.biologic-db.org",
  port = 6008,
  pwd = db.pwd,
  user = "boeings",
  cat.ref.db = "reference_categories_db_new",
  cat.ref.db.table = "cs_lab_categories",
  gene.vector = gene.vec,
  gene.id = "hgnc_symbol", # options hgnc_symbol, mgi_symbol
  mm.hs.conversion.file = "Y:/working/boeings/Projects/reference_data/20160303.homologene.data.txt",
  cat_name = "lung_cancer_late_subclonal_driver_genes",
  cat_type = "cs_lab",
  data_source = "Swanton lab",
  comments_1 = "",
  comments_2 = "",
  new.lab.category.table = FALSE,
  cat.description.db = "internal_categories",
  cat.description.db.table = "category_description",
  cat.description.text = "Subclonal late driver genes, as compiled by the Swanton lab",
  lab.name = "Swanton",
  replaceExistingCatName = TRUE
) {
    ############################################################################
    ## Check if table exists and create it if not

    ## Done
    ############################################################################

    ## Preparind gene.vector ##
    gene.vector <- na.omit(gene.vector)
    gene.vector <- gene.vector[gene.vector != ""]
    gene.vector <- as.vector(unique(gene.vector))

    ## Annotate genes ##
    #########################
    # Function################
    #########################
    make.mm.hs.conversion.table <- function(mm.hs.conversion.file) {
        cwd <- getwd()
        df.ncbi <- read.delim(mm.hs.conversion.file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
        names(df.ncbi)[1] <- "conversion_id"
        names(df.ncbi)[2] <- "taxon_id"
        names(df.ncbi)[4] <- "gene_name"

        # Keep only mouse and human rows
        df.hs <- unique(df.ncbi[df.ncbi$taxon_id == 9606, c("conversion_id", "gene_name")])
        names(df.hs)[2] <- "hs_gene_name"
        df.ms <- unique(df.ncbi[df.ncbi$taxon_id == 10090, c("conversion_id", "gene_name")])
        names(df.ms)[2] <- "ms_gene_name"

        df.conversion <- unique(merge(df.hs, df.ms, by.x = "conversion_id", by.y = "conversion_id"))
        df.conversion$conversion_id <- NULL
        setwd(cwd)
        return(df.conversion)
    }
    # end of function
    df.conversion <- make.mm.hs.conversion.table(mm.hs.conversion.file)
    names(df.conversion) <- c("hgnc_symbol", "mgi_symbol")

    assign(gene.id, gene.vector)
    df.new <- data.frame(get(gene.id))
    names(df.new) <- gene.id


    df.conversion <- df.conversion[df.conversion[, gene.id] %in% df.new[, gene.id], ]


    df.new <- merge(df.new, df.conversion, by.x = gene.id, by.y = gene.id, all = TRUE)
    df.new[is.na(df.new)] <- ""
    df.new <- unique(df.new[df.new[, gene.id] != "", ])

    formatGeneVec <- function(gene.vec) {
        gene.vec <- na.omit(gene.vec)
        gene.vec <- gene.vec[gene.vec != ""]
    }

    hgnc_symbol <- paste0(";", paste0(formatGeneVec(df.new$hgnc_symbol), collapse = ";"), ";")
    mgi_symbol <- paste0(";", paste0(formatGeneVec(df.new$mgi_symbol), collapse = ";"), ";")


    ## Created dependent vectors ##
    # cat_name = rep(cat_name, length(gene.vector))
    # cat_type = rep(cat_type, length(gene.vector))
    # data_source = rep(data_source, length(gene.vector))
    # comments_1 = rep(comments_1, length(gene.vector))
    # comments_2 = rep(comments_2, length(gene.vector))
    cat_item_size <- length(gene.vector)

    ############################################################################
    ## Determine if cat exists                                                ##
    query <- paste0(
        "SELECT * FROM information_schema.tables WHERE table_schema = '", cat.ref.db, "' AND table_name = '", cat.ref.db.table, "' LIMIT 1;"
    )

    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = db.pwd,
        host = host,
        port = port,
        dbname = cat.ref.db
    )

    dfTest <- DBI::dbGetQuery(dbDB, query)


    if (nrow(dfTest) == 0) {
        query <- paste0("CREATE TABLE ", cat.ref.db.table, " LIKE ag_lab_categories;")
    }

    res <- DBI::dbGetQuery(dbDB, query)
    DBI::dbDisconnect(dbDB)

    ## Done                                                                   ##
    ############################################################################

    library(RMySQL)
    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        password = db.pwd,
        host = host,
        port = port,
        dbname = cat.ref.db
    )

    query <- paste0(
        "SELECT DISTINCT cat_id, cat_name FROM ",
        cat.ref.db.table,
        " WHERE cat_name = '", cat_name, "'"
    )

    dfTest <- DBI::dbGetQuery(dbDB, query)
    DBI::dbDisconnect(dbDB)
    updateCat <- FALSE

    if (nrow(dfTest) == 1) {
        cat_id <- dfTest[, "cat_id"]
        updateCat <- TRUE
    } else {
        dbDB <- DBI::dbConnect(
            RMySQL::MySQL(),
            user = user,
            password = pwd,
            dbname = cat.ref.db,
            host = host,
            port = port
        )

        ## Set default ##
        next.id <- 1
        max.value <- 0

        max.value <- as.numeric(
            DBI::dbGetQuery(
                dbDB,
                paste(
                    "SELECT MAX(row_names) FROM ",
                    cat.ref.db.table,
                    sep = ""
                )
            )
        )
        if (!is.na(max.value)) {
            df.ref <- DBI::dbGetQuery(dbDB, paste("SELECT DISTINCT cat_id FROM ", cat.ref.db.table, sep = ""))
            ids <- unique(df.ref$cat_id)
            ids <- as.numeric(sapply(ids, function(x) unlist(strsplit(x, paste(cat.ref.db.table, "__", sep = "")))[2]))
            next.id <- max(ids) + 1
        } else {
            max.value <- 0
        }
        # df.ref = dbGetQuery(dbDB, "SELECT DISTINCT * FROM js_lab_categories WHERE cat_id = 'not_existing'")
        DBI::dbDisconnect(dbDB)


        cat_id <- paste(cat.ref.db.table, "__", next.id, sep = "")
    }

    dbDB <- DBI::dbConnect(
        RMySQL::MySQL(),
        user = user,
        password = pwd,
        dbname = cat.ref.db,
        host = host,
        port = port
    )
    df.ref <- DBI::dbGetQuery(dbDB, "SELECT DISTINCT * FROM js_lab_categories WHERE cat_id = 'not_existing'")
    DBI::dbDisconnect(dbDB)

    ## Get current reference category format from db ##


    ## Get default cat column names ##
    ## Current df.ref column names and order:
    # [1] "hgnc_symbol"   "mgi_symbol"    "cat_id"        "cat_name"      "cat_type"      "data_source"   "comments_1"
    # [8] "comments_2"    "cat_item_size" "row_names"

    add.internal.cat.description <- FALSE
    if (comments_1[1] == "") {
        comments_1 <- paste0("category.description.php?cat_id=", cat_id)
        add.internal.cat.description <- TRUE
    }


    df.cat.new <- data.frame(
        hgnc_symbol,
        mgi_symbol,
        cat_id,
        cat_name,
        cat_type,
        data_source,
        comments_1,
        comments_2,
        cat_item_size,
        stringsAsFactors = FALSE
    )


    # Consider only genes that are pesent in df.data

    # Prepare data table
    # df.ref$row_names = NULL
    df.cat.new[["row_names"]] <- 0

    if (!updateCat) {
        df.cat.new[["row_names"]] <- max.value + 1
    }

    df.cat.new <- df.cat.new[, names(df.ref)]


    # Upload to database

    dbDB <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = pwd, dbname = cat.ref.db, host = host, port = port)
    if (new.lab.category.table) {
        DBI::dbGetQuery(dbDB, paste("DROP TABLE IF EXISTS ", cat.ref.db.table, sep = ""))
    }

    uploaded <- FALSE
    while (!uploaded) {
        tryCatch(
            {
                killDbConnections()
                dbDB <- DBI::dbConnect(MySQL(), user = user, password = pwd, dbname = cat.ref.db, host = host, port = port)
                if (updateCat) {
                    query <- paste0(
                        "UPDATE ", cat.ref.db.table,
                        " SET hgnc_symbol='", df.cat.new[, "hgnc_symbol"],
                        "', mgi_symbol='", df.cat.new[, "mgi_symbol"],
                        # "' cat_id='",df.cat.new[,"cat_id"],
                        "', cat_name='", df.cat.new[, "cat_name"],
                        "', cat_type='", df.cat.new[, "cat_type"],
                        "', data_source='", df.cat.new[, "data_source"],
                        "', comments_1='", df.cat.new[, "comments_1"],
                        "', comments_2='", df.cat.new[, "comments_2"],
                        "', cat_item_size='", df.cat.new[, "cat_item_size"],
                        "' WHERE cat_id = '", df.cat.new[, "cat_id"], "'"
                    )
                    DBI::dbGetQuery(dbDB, query)
                } else {
                    query <- paste0(
                        "INSERT INTO ", cat.ref.db.table,
                        " (",
                        paste0(names(df.cat.new), collapse = ", "),
                        ") VALUES ('",
                        paste0(as.vector(t(df.cat.new[1, ])), collapse = "','"),
                        "')"
                    )


                    DBI::dbGetQuery(dbDB, query)

                    # dbWriteTable(
                    #     dbDB,
                    #     paste0(cat.ref.db,".",cat.ref.db.table),
                    #     df.cat.new,
                    #     row.names= FALSE,
                    #     overwrite=FALSE,
                    #     append=TRUE
                    # )
                }


                uploaded <- TRUE
                # dbDisconnect(dbDB)
            },
            error = function(e) {
                cat("Upload errror :", conditionMessage(e), "\n")
            }
        )
    }

    # dbWriteTable(dbDB, dataTable, df.new, row.names= FALSE, overwrite=FALSE, append=TRUE)

    if (new.lab.category.table) {
        DBI::dbGetQuery(dbDB, paste("ALTER TABLE `", cat.ref.db.table, "` ADD UNIQUE(`row_names`)", sep = ""))
        DBI::dbGetQuery(dbDB, paste("ALTER TABLE `", cat.ref.db.table, "` ADD PRIMARY KEY(`row_names`)", sep = ""))


        DBI::dbGetQuery(dbDB, paste("ALTER TABLE ", cat.ref.db.table, "
                               CHANGE `hgnc_symbol` `hgnc_symbol` LONGTEXT CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `mgi_symbol` `mgi_symbol` LONGTEXT CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `cat_name` `cat_name` VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `cat_id` `cat_id` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `cat_type` `cat_type` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `data_source` `data_source` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `comments_1` `comments_1` VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `comments_2` `comments_2` VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci ,
                               CHANGE `cat_item_size` `cat_item_size` INT(5) NULL DEFAULT NULL,
                               CHANGE `row_names` `row_names` BIGINT(8) NULL DEFAULT NULL",
            sep = ""
        ))
    }
    DBI::dbDisconnect(dbDB)

    # Add description
    if (add.internal.cat.description) {
        ## Escape ##
        # cat.description.text <- gsub("\\'", "\\'", cat.description.text)
        dbDB <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = pwd, dbname = cat.description.db, host = host, port = port)
        insert.query <- paste0("INSERT INTO `", cat.description.db, "`.`", cat.description.db.table, "` (`cat_id`, `cat_name`, `cat_description`, `created_by`, `lab`, `creation_date`) VALUES ('", cat_id[1], "', '", cat_name[1], "', '", cat.description.text, "', '", data_source[1], "', '", lab.name, "', CURDATE())")
        DBI::dbGetQuery(dbDB, insert.query)
        DBI::dbDisconnect(dbDB)
    }
    string <- paste0(cat_id, " with cat_name ", cat_name, " added.")
    print(string)
    return(cat_id)
}


###############################################################################
## (21) msigdb.gmt2refDB()                                                   ##
###############################################################################
#' @title msigdb.gmt2refDB
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
msigdb.gmt2refDB <- function(
  df.gmt = "read.delim(gmt.file, header=FALSE, sep = '\t', stringsAsFactors = FALSE)",
  host = "www.biologic-db.org",
  port = port,
  db.user = "boeings",
  pwd = "pwd",
  ref.db = "reference_database",
  ref.db.table = "reference database table name",
  cat_type = "mysigdb_c5",
  data_source = "Broad Institute",
  keep.gene.values = FALSE,
  gene.id = "hgnc_symbol",
  create.new.table = FALSE,
  mm.hs.conversion.file = "C:/Users/boeing01/Desktop/homologene.data"
) {
    ## Load tab delimited gmt file ##
    # setwd(dataDir)
    ## Load and generate file for ID conversion ##
    # mm.hs.conversion.file = "Y:/working/boeings/Projects/reference_data/20160303.homologene.data.txt"

    #########################
    # Function################
    #########################
    make.mm.hs.conversion.table <- function(mm.hs.conversion.file) {
        cwd <- getwd()
        df.ncbi <- read.delim(mm.hs.conversion.file, header = FALSE, sep = "\t", stringsAsFactors = FALSE)
        names(df.ncbi)[1] <- "conversion_id"
        names(df.ncbi)[2] <- "taxon_id"
        names(df.ncbi)[4] <- "gene_name"

        # Keep only mouse and human rows
        df.hs <- unique(df.ncbi[df.ncbi$taxon_id == 9606, c("conversion_id", "gene_name")])
        names(df.hs)[2] <- "hs_gene_name"
        df.ms <- unique(df.ncbi[df.ncbi$taxon_id == 10090, c("conversion_id", "gene_name")])
        names(df.ms)[2] <- "ms_gene_name"

        df.conversion <- unique(merge(df.hs, df.ms, by.x = "conversion_id", by.y = "conversion_id"))
        df.conversion$conversion_id <- NULL
        setwd(cwd)
        names(df.conversion) <- c("hgnc_symbol", "mgi_symbol")
        return(df.conversion)
    }
    # end of function
    df.conversion <- make.mm.hs.conversion.table(mm.hs.conversion.file)

    ## Ensure that df.gmt is a data.frame ##
    df.gmt <- data.frame(df.gmt)

    ## Condense gene columns 3:n into column 3##
    df.genes <- df.gmt[, 3:ncol(df.gmt)]
    df.gmt <- df.gmt[, 1:2]
    df.gmt[["hgnc_symbol"]] <- ""
    df.gmt[["mgi_symbol"]] <- ""
    names(df.gmt)[1] <- "cat_name"
    names(df.gmt)[2] <- "comments_1"


    df.gmt[["cat_item_size"]] <- 0

    ###############################################################################
    ## Adding all relevant database columns to df.gmt                            ##
    # To be added
    col.vec <- c(
        "hgnc_symbol",
        "mgi_symbol",
        "cat_id",
        "cat_name",
        "cat_type",
        "data_source",
        "comments_1",
        "comments_2",
        "cat_item_size",
        "row_names"
    )

    ## Check if dbTablename already exists, and if so, get cat_id vector ##
    library(RMySQL)
    dbDB <- dbConnect(
        MySQL(),
        user = db.user,
        password = db.pwd,
        host = host,
        port = port,
        dbname = ref.db
    )
    tables <- as.vector(dbGetQuery(dbDB, paste0("SHOW TABLES IN ", ref.db))[, 1])

    if (is.na(match(ref.db.table, tables)) | create.new.table) {
        ## if table does not exist yet ##
        first.id <- 1
        next.row <- 1
    } else {
        ## table exist already and need to be appended ##
        cat.ids <- dbGetQuery(dbDB, paste0("SELECT DISTINCT cat_id FROM ", ref.db.table))$cat_id
        ids <- as.numeric(sapply(cat.ids, function(x) unlist(strsplit(x, "__"))[2]))
        first.id <- max(ids) + 1

        next.row <- as.numeric(dbGetQuery(dbDB, paste0("SELECT MAX(row_names) FROM ", ref.db.table)))
        next.row <- next.row + 1
    }

    dbDisconnect(dbDB)


    df.gmt[["cat_id"]] <- paste0(ref.db.table, "__", (first.id:(first.id + nrow(df.gmt) - 1)))

    df.gmt[["cat_type"]] <- rep(cat_type, nrow(df.gmt))
    df.gmt[["data_source"]] <- rep(data_source, nrow(df.gmt))

    df.gmt[["comments_2"]] <- ""


    ## Done adding all relevant database columns to df.gmt                       ##
    ###############################################################################

    ## Adding mgi and hgnc gene names ##
    for (i in 1:nrow(df.gmt)) {
        gene.vec <- unique(as.vector(t(df.genes[i, ])))
        gene.vec <- na.omit(gene.vec)
        gene.vec <- gene.vec[gene.vec != ""]

        df.gmt[i, "cat_item_size"] <- length(gene.vec)

        df.gene <- data.frame(gene.vec, stringsAsFactors = FALSE)
        df.gene[["gene_name"]] <- as.vector(sapply(gene.vec, function(x) unlist(strsplit(x, ","))[1]))
        df.gene[["value"]] <- as.vector(sapply(gene.vec, function(x) unlist(strsplit(x, ","))[2]))

        if (unique(df.gene$value)[1] == "" | is.na(df.gene$value)[1]) {
            numeric.values.present <- FALSE
        } else {
            numeric.values.present <- TRUE
        }

        if (gene.id == "hgnc_symbol") {
            names(df.gene) <- gsub("gene_name", "hgnc_symbol", names(df.gene))
            names(df.gene) <- gsub("value", "hgnc_value", names(df.gene))
            df.temp <- df.conversion[df.conversion$hgnc_symbol %in% as.vector(df.gene$hgnc_symbol), ]
            # df.gene <- merge(df.gene, df.temp, by.x = "gene_name", by.y = "hgnc_symbol", all= TRUE)
            df.gene <- merge(df.gene, df.temp, by.x = "hgnc_symbol", by.y = "hgnc_symbol", all = TRUE)
            df.gene[is.na(df.gene)] <- ""
            df.gene[["mgi_value"]] <- ""
            df.gene[df.gene$mgi_symbol != "", "mgi_value"] <- df.gene[df.gene$mgi_symbol != "", "hgnc_value"]
        } else if (gene.id == "mgi_symbol") {
            names(df.gene) <- gsub("gene_name", "mgi_symbol", names(df.gene))
            names(df.gene) <- gsub("value", "mgi_value", names(df.gene))
            df.temp <- df.conversion[df.conversion$mgi_symbol %in% as.vector(df.gene$mgi_symbol), ]
            df.gene <- merge(df.gene, df.temp, by.x = "mgi_symbol", by.y = "mgi_symbol", all = TRUE)
            df.gene[is.na(df.gene)] <- ""
            df.gene[["hgnc_value"]] <- ""
            df.gene[df.gene$mgi_symbol != "", "hgnc_value"] <- df.gene[df.gene$mgi_symbol != "", "mgi_value"]
        } else {
            print("Error: No valid gene id provided. Allowed: hgnc_symbol or mgi_symbol")
            return()
        }

        if (i %% 1000 == 0) {
            print(paste0(i, " categories processed..."))
        }
        # print(
        #  paste0(
        #    df.gmt[i,1],
        #    ": total genes:",
        #    length(gene.vec),
        #    "; hgnc_symbol:",
        #    length(unique(df.gene$hgnc_symbol)),
        #    "; mgi_symbol:",
        #    length(unique(df.gene$mgi_symbol))
        #  )
        # )

        ## Check if data values are present ##

        # Create hgnc string
        df.temp <- unique(df.gene[df.gene$hgnc_symbol != "", c("hgnc_symbol", "hgnc_value")])

        if (numeric.values.present) {
            hgnc.string <- paste0(df.temp$hgnc_symbol, "(", df.temp$hgnc_value, ")")
        } else {
            hgnc.string <- df.temp$hgnc_symbol
        }

        hgnc.string <- paste0(";", paste0(hgnc.string, collapse = ";"), ";")
        df.gmt[i, "hgnc_symbol"] <- hgnc.string

        ## Create mgi string ##
        df.temp <- unique(df.gene[df.gene$mgi_symbol != "", c("mgi_symbol", "mgi_value")])
        if (numeric.values.present) {
            mgi.string <- paste0(df.temp$mgi_symbol, "(", df.temp$mgi_value, ")")
        } else {
            mgi.string <- df.temp$mgi_symbol
        }
        mgi.string <- paste0(";", paste0(mgi.string, collapse = ";"), ";")
        df.gmt[i, "mgi_symbol"] <- mgi.string
    }

    ## Re-order df.gmt ##
    df.gmt[["row_names"]] <- next.row:(nrow(df.gmt) + next.row - 1)
    df.gmt <- df.gmt[, col.vec]


    ## Upload to database ##
    library(RMySQL)
    dbDB <- dbConnect(
        drv = RMySQL::MySQL(),
        user = db.user,
        password = db.pwd,
        dbname = ref.db,
        host = host,
        port = port
    )

    if (create.new.table) {
        dbGetQuery(
            dbDB,
            paste(
                "DROP TABLE IF EXISTS ",
                ref.db.table,
                sep = ""
            )
        )
    }


    dbWriteTable(
        dbDB,
        ref.db.table,
        df.gmt,
        row.names = FALSE,
        append = TRUE,
        overwrite = FALSE
    )


    if (create.new.table) {
        resp <- dbGetQuery(
            dbDB,
            paste(
                "ALTER TABLE `",
                ref.db.table,
                "` ADD UNIQUE(`row_names`)",
                sep = ""
            )
        )

        resp <- dbGetQuery(
            dbDB,
            paste(
                "ALTER TABLE `",
                ref.db.table,
                "` ADD PRIMARY KEY(`row_names`)",
                sep = ""
            )
        )

        resp <- dbGetQuery(
            dbDB,
            paste("ALTER TABLE ",
                ref.db.table,
                " CHANGE `hgnc_symbol` `hgnc_symbol` LONGTEXT CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `mgi_symbol` `mgi_symbol` LONGTEXT CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `cat_name` `cat_name` VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `cat_id` `cat_id` VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `cat_type` `cat_type` VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `data_source` `data_source` VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `comments_1` `comments_1` VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `comments_2` `comments_2` VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci ,
            CHANGE `cat_item_size` `cat_item_size` INT(5) NULL DEFAULT NULL,
            CHANGE `row_names` `row_names` BIGINT(8) NULL DEFAULT NULL",
                sep = ""
            )
        )
    }
    dbDisconnect(dbDB)
} # end of function
