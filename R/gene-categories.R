# End of function


###############################################################################
# (9A) create.GSEA.rnk.files                                                  #
###############################################################################
# Create rnk files for all logFC comparisons
#' Write GSEA pre-ranked (.rnk) files for all contrasts
#'
#' @description
#' For every column of a result table whose name matches `GSEA.colum.type`
#' (e.g. the DESeq2 `stat` columns), writes a two-column `.rnk` file (gene
#' symbol, ranking value) for GSEA Preranked. Part B (analysis) of the bulk
#' RNA-seq workflow, before running GSEA on the HPC.
#'
#' @param localWorkDir Character. Project work directory (ending in `/`); used
#'   only to build the default `GSEADir`.
#' @param df.dataTable Data frame with a gene-symbol column and one or more
#'   ranking columns.
#' @param GSEA.colum.type Character, default `"stat"`. Regular expression that
#'   selects the ranking columns; also the column name in the output files.
#' @param gene.symbol.column.name Character, default `"hgnc_symbol"`. Gene
#'   symbol column.
#' @param medianCollapse Logical, default `TRUE`. Not used: duplicated symbols
#'   are always median-collapsed.
#' @param GSEADir Character or `NULL` (default). Output directory (ending in
#'   `/`); `NULL` means `<localWorkDir>GSEA/`.
#' @return Invisibly, the character string
#'   `"GSEA .rnk for all contrasts were created in <GSEADir>"` (the value of the
#'   final `print()`). The useful output is the files written.
#' @details
#' For each selected column:
#' * keep unique (symbol, value) pairs, sort ascending, drop `NA` and empty
#'   symbols/values, coerce values to numeric;
#' * replace the value of duplicated symbols by their median and de-duplicate.
#' @section Side effects:
#'   Creates `GSEADir` if missing and writes `<GSEADir><column name>.rnk`
#'   (tab-delimited, header, unquoted, carriage-return `\r` line endings).
#'   Prints a message.
#' @note Errors if no column matches `GSEA.colum.type`. The pattern also
#'   matches substrings (e.g. `stat` matches `status`).
#' @examples
#' \dontrun{
#' create.gsea.rnk.files(
#'     localWorkDir = Obio@parameterList$localWorkDir,
#'     df.dataTable = Obio@databaseTable,
#'     GSEA.colum.type = "_stat_",
#'     gene.symbol.column.name = Obio@parameterList$geneIDcolumn,
#'     GSEADir = paste0(Obio@parameterList$localWorkDir, "GSEA/")
#' )
#' }
#' @seealso [create.GSEA.table()], [create.gmt.file.from.ref.data.table()]
#' @family gene category functions
#' @export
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

    ## One .rnk file per matching column; errors if no column matches.
    for (i in 1:length(stat.samples)) {
        df.rnk <- unique(df.dataTable[, c(gene.symbol.column.name, stat.samples[i])])
        df.rnk <- df.rnk[order(df.rnk[, stat.samples[i]]), ]
        names(df.rnk) <- c(gene.symbol.column.name, GSEA.colum.type)
        df.rnk <- na.omit(df.rnk)
        stat.col.name <-
            names(df.rnk)[grep(GSEA.colum.type, names(df.rnk))]
        ## Drop empty values and empty gene symbols.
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

        ## Always median-collapses (the medianCollapse argument is not checked).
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
            ## Carriage-return line endings, as expected by the GSEA desktop workflow.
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
#' Convert a reference-category table to GMT layout
#'
#' @description
#' Converts a category table as stored in the `reference_categories_db_new`
#' database (one row per category, genes as a `;`-separated string) into a
#' rectangular data frame in GMT layout. Used to prepare gene-set files for GSEA
#' (Part B, analysis).
#'
#' @param df.cat Data frame with columns `cat_id`, `cat_name`, `comments_1` and
#'   the gene column named by `gene.id.column`.
#' @param gene.id.column Character, default `"hgnc_symbol"`. Column holding the
#'   `;`-separated gene symbols.
#' @return A data frame (character columns `V1`, `V2`, ...), one row per
#'   category with at least one gene: `V1` = `cat_name`, `V2` = `comments_1`,
#'   then the genes, right-padded with `""` to the length of the largest
#'   category. Row names are the `cat_id`s.
#' @details
#' * Empty gene entries are dropped; categories with no genes are removed.
#' * Gene lists and the name/comment columns are combined by position, so
#'   `df.cat` must not contain duplicated `cat_id`s.
#' @section Side effects:
#'   None.
#' @examples
#' \dontrun{
#' df.cat <- import.db.table.from.db(dbtable = "mysigdb_h_hallmarks", password = db.pwd)
#' df.gmt <- dbcat2gmt(df.cat, gene.id.column = "hgnc_symbol")
#' write.table(df.gmt, "hallmarks.gmt", sep = "\t", col.names = FALSE,
#'     row.names = FALSE, quote = FALSE)
#' }
#' @seealso [create.gmt.file.from.ref.data.table()], [import.db.table.from.db()]
#' @family gene category functions
#' @export
dbcat2gmt <- function(
  df.cat, # As downloaded from reference_categories_db_new database
  gene.id.column = "hgnc_symbol"
) {
    ## One list element per category: vector of genes split from the ';' string.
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
    ## Pad every gene vector with "" so all rows have equal length.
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
    ## Prepend cat_name and comments_1 (positional match to cat.list).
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
#' Download reference-category tables and convert them to GMT layout
#'
#' @description
#' Downloads one or more category tables from the reference-category MySQL
#' database, stacks them and converts them with [dbcat2gmt()]. Used to make GMT
#' files for GSEA in Part B (analysis).
#'
#' @param host Character, default `"www.biologic-db.org"`. MySQL host.
#' @param port Numeric, default `6008`. MySQL port.
#' @param dbname Character, default `"reference_categories_db_new"`. Database.
#' @param dataTable Character vector, default `"st_lab_categories"`. Table(s) to
#'   download; all must have the same columns.
#' @param pwd Character. MySQL password; required (no default). Until 0.1.0 a
#'   credential was hardcoded here as the default.
#' @param user Character, default `"boeings"`. MySQL user.
#' @param gene.id.column Character, default `"hgnc_symbol"`. Passed to
#'   [dbcat2gmt()].
#' @return A data frame in GMT layout as returned by [dbcat2gmt()].
#' @details
#' * Runs `SELECT DISTINCT * FROM <table>` per table and `rbind()`s the results.
#' * The error handler of the `tryCatch()` takes no argument, so a query error
#'   is not caught as intended.
#' @section Side effects:
#'   Opens and closes one MySQL connection per table (read-only queries).
#'   Attaches RMySQL with `library()`.
#' @examples
#' \dontrun{
#' df.gmt <- create.gmt.file.from.ref.data.table(
#'     dbname = "reference_categories_db_new",
#'     dataTable = c("mysigdb_h_hallmarks", "ag_lab_categories"),
#'     pwd = db.pwd,
#'     user = db.user,
#'     gene.id.column = "hgnc_symbol"
#' )
#' }
#' @seealso [dbcat2gmt()], [create.gsea.rnk.files()]
#' @family gene category functions
#' @export
create.gmt.file.from.ref.data.table <- function(
  host = "www.biologic-db.org",
  port = 6008,
  dbname = "reference_categories_db_new",
  dataTable = "st_lab_categories",
  pwd,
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
            ## NOTE: handler takes no argument, so it errors itself when called.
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
            ## Stack all downloaded tables.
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
#' Collate GSEA results, upload them and create website parameters
#'
#' @description
#' Collates GSEA Preranked report tables from a GSEA output directory, keeps
#' categories with FDR <= 0.05, annotates them with reference-category metadata
#' from the database, writes shell scripts to collect the enrichment plots,
#' uploads the table to the `enriched_categories` database and returns the PHP
#' parameter lines for the project website. Part B/C (analysis, database upload)
#' of the bulk RNA-seq workflow.
#'
#' @param GSEADir Character. Directory containing the GSEA result folders (names
#'   containing `Gsea`; the first 10 characters identify the contrast).
#' @param logFC.column.name Character, default `"logFC"`. Regular expression for
#'   the logFC columns of `df.dataTable`; characters 18-50 of their names are
#'   used as contrast labels in the `padj_` / `NES_` column names.
#' @param host Character, default `"www.biologic-db.org"`. MySQL host.
#' @param refdbname Character, default `"reference_categories_db_new"`.
#'   Database holding the reference category tables.
#' @param refDBTableName Character. Name of the table created in the
#'   `enriched_categories` database. Default
#'   `paste0(project.code, "_VTL_ES_enriched_categories_table")`.
#' @param db.user Character. MySQL user. The default `db.user` refers to itself
#'   and errors unless the argument is supplied.
#' @param db.password Character. Not used; the body reads the global variable
#'   `db.pwd` instead. The default `db.pwd` is that global variable.
#' @param tables Character vector of reference-category table names. The default
#'   `tables` refers to itself and errors unless the argument is supplied.
#' @param df.dataTable Data frame whose column names contain the logFC columns.
#' @param outputDir Character, default `""`. Directory for the
#'   `<project.code>.enriched.categories.txt` file (normally
#'   `<projectDir>/outputs`); created if missing. If `""`, `GSEADir` is used.
#' @param project.code Character, default `"p001"`. Project code used in file
#'   and table names.
#' @return A character vector of PHP lines for the website settings file:
#'   a header, `$enriched_categories_table`, `$enriched_padj_cols` (NES column
#'   names) and `$image_link_array`.
#' @details
#' * Each result folder must contain exactly two `gsea_report*.xls` files
#'   (positive and negative); columns `NAME`, `FDR.q.val`, `NES` are kept.
#' * Contrasts are merged on `NAME`; missing values are set to `"1"`.
#' * Category metadata (`cat_id`, `cat_type`, `data_source`, `comments_1`,
#'   `comments_2`, `cat_item_size`) is joined via upper-cased, underscore
#'   `cat_name` (non-MSigDB tables) to the GSEA `NAME`.
#' * `gsea_display_score` = sum of the `padj_` columns.
#' @section Side effects:
#'   * Changes the working directory repeatedly (`GSEADir`, result folders,
#'     `outputDir`) and does not restore it.
#'   * Writes in `GSEADir`: `<contrast>.file.transfer.sh` per contrast,
#'     `GSEAmasterscript.sh`, `GSEAplotfileTransfer.sh` and `temp.file.txt`.
#'   * Writes `<project.code>.enriched.categories.txt` in `outputDir`.
#'   * Database: reads the reference tables; creates (drops and re-creates)
#'     table `refDBTableName` in database `enriched_categories` via
#'     [upload.datatable.to.database()].
#'   * Reads global variables `db.pwd` and `port` (no `port` argument exists).
#'   * Attaches RMySQL with `library()`; prints messages.
#' @note Requires the global variables `db.pwd` and `port`. Only the last
#'   contrast's transfer script is listed in `GSEAplotfileTransfer.sh`.
#' @examples
#' \dontrun{
#' gsea.lines <- create.GSEA.table(
#'     GSEADir = paste0(Obio@parameterList$localWorkDir, "GSEA/"),
#'     logFC.column.name = "logFC",
#'     refDBTableName = paste0(project.code, "_GSEA_enriched_categories_table"),
#'     db.user = db.user,
#'     db.password = db.pwd,
#'     tables = c("mysigdb_h_hallmarks", "mysigdb_c2_1329_canonical_pathways"),
#'     df.dataTable = Obio@databaseTable,
#'     outputDir = paste0(Obio@parameterList$projectDir, "outputs/"),
#'     project.code = project.code
#' )
#' }
#' @seealso [create.gsea.rnk.files()], [import.db.table.from.db()],
#'   [upload.datatable.to.database()]
#' @family gene category functions
#' @export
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
    ## Reads the two gsea_report*.xls files (pos/neg) of one GSEA result folder.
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
    ## Contrast ID = first 10 characters of the GSEA result folder name.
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
        ## Keep significant categories only (FDR <= 0.05).
        assign(name.all, get(name.all)[get(name.all)$FDR.q.val <= 0.05, ])

        if (j == 1) {
            all.samples.vector <- name.all

            enriched.categories <- get(name.all)
            names(enriched.categories)[which(names(enriched.categories) == "FDR.q.val")] <- paste("padj_", substr(logFC.samples[j], 18, 50), sep = "")
            names(enriched.categories)[which(names(enriched.categories) == "NES")] <- paste("NES_", substr(logFC.samples[j], 18, 50), sep = "")
        } else {
            all.samples.vector <- append(all.samples.vector, name.all)
            enriched.categories <- merge(enriched.categories, get(name.all), by.x = "NAME", by.y = "NAME", all = TRUE)
            ## Categories not significant in a contrast get padj/NES "1".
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
        ## Precedence: (3:length(x)) - 1 = 2:(length(x) - 1), i.e. drops 'enplot' prefix and number suffix.
        cat_names <- sapply(cat_names, function(x) paste(x[3:length(x) - 1], collapse = "_"))

        ## Escape all ( and ) in full path list
        ## Escape shell metacharacters for the cp commands.
        full.path.list <- gsub("\\(", "\\\\\\(", full.path.list)
        full.path.list <- gsub("\\)", "\\\\\\)", full.path.list)

        full.path.list <- gsub("\\&", "\\\\\\&", full.path.list)
        full.path.list <- gsub("\\;", "\\\\\\;", full.path.list)

        full.path.list <- gsub("\\'", "\\\\\\'", full.path.list)

        df.files <- data.frame(full.file.list, full.path.list, cat_names, full.target.list, contrast.list)


        # Create shell script to transfer all png.files
        # Destinatin folder GSEA/enrichment_plots

        setwd(GSEADir)
        ## NOTE: gseaTrVec is always empty, so gseaShVec keeps only the last contrast.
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
        ## Write per-contrast copy script into GSEADir.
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
    ## Uses global variables port and db.pwd (not function arguments).
    for (i in 1:length(tables)) {
        temp.cat.list <- import.db.table.from.db(
            host = host,
            port = port,
            dbname = refdbname,
            dbtable = tables[i],
            ## NOTE: global db.pwd; the db.password argument is not used.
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


        ## Normalise non-MSigDB names to the GSEA style (upper case, underscores).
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
        ## Write/read round trip re-types columns and turns NA into "".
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
        ## Display score = sum of padj over contrasts (lower = more enriched).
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

    ## Drops and re-creates the table in the enriched_categories database.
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
#' Score reference categories by overlap with a gene list
#'
#' @description
#' Prepares a reference-category table for a lab category selection table: for
#' each category counts how many genes of a list of relevant genes it contains
#' and computes a weight (count / category size). Part C (database) helper for
#' the category-selection views of the website.
#'
#' @param df.ref Data frame of reference categories with columns `cat_name`,
#'   `cat_id`, `hgnc_symbol`, `mgi_symbol`, `cat_item_size`, `comments_1`.
#'   Default `"reference table"` is a placeholder.
#' @param cat_group_name Character, default `"Tybulewicz lab"`. Value for the
#'   new `cat_group` column.
#' @param reference.gene.vector Character vector of genes. Used only when no
#'   variable `relevant.genes` exists: the body reads `relevant.genes` (set by
#'   the house templates) if it can be found. Default is a placeholder string.
#' @param ref.gene.vec.id Character, default `"hgnc_symbol"`. Gene column of
#'   `df.ref` to compare against (`;`-separated, optional `(value)` suffixes).
#' @param cat_views Not used (the `cat_views` column is always 0). Default `NA`.
#' @return A data frame: unique rows of `df.ref[, c("cat_name", "cat_id",
#'   "cat_item_size", "comments_1")]` plus `cat_group`, `cat_count` (overlap with
#'   `relevant.genes`, using exact or upper-case matching, whichever is larger),
#'   `cat_weight` (`round(cat_count / cat_item_size, 2)`, 0 if size is 0) and
#'   `cat_views` (0).
#' @section Side effects:
#'   Reads the variable `relevant.genes` if it exists (house templates). May
#'   print a counter once after the loop.
#' @note If a variable `relevant.genes` exists it is used instead of
#'   `reference.gene.vector` (behaviour of all earlier versions). Without it the
#'   function used to fail; it now falls back to `reference.gene.vector`.
#' @examples
#' \dontrun{
#' relevant.genes <- c("Vav1", "Rac2", "Zap70")
#' df.sel <- add2labCatSelectionDBtable(
#'     df.ref = import.db.table.from.db(dbtable = "ag_lab_categories", password = db.pwd),
#'     cat_group_name = "Tybulewicz lab",
#'     reference.gene.vector = relevant.genes,
#'     ref.gene.vec.id = "mgi_symbol"
#' )
#' }
#' @seealso [add.category.to.lab.reference.table.hs()], [import.db.table.from.db()]
#' @family gene category functions
#' @export
add2labCatSelectionDBtable <- function(
  df.ref = "reference table",
  cat_group_name = "Tybulewicz lab",
  reference.gene.vector = "reference gene vector",
  ref.gene.vec.id = "hgnc_symbol",
  cat_views = NA
) {
    ## The gene universe is read from a variable named relevant.genes (set by the house
    ## templates). If no such variable exists, use reference.gene.vector instead of failing.
    if (!exists("relevant.genes")) {
        relevant.genes <- reference.gene.vector
    }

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

    if (nrow(df.ref) > 0) {
        ## Overlap counts per category. sum(relevant.genes %in% g) equals the sum,
        ## over the unique genes u of a category, of how often u occurs in
        ## relevant.genes; those occurrence counts are looked up in a table built
        ## once, instead of matching all relevant genes against every category.
        relTab <- table(as.character(relevant.genes))
        relTabUp <- table(as.character(toupper(relevant.genes)))
        countIn <- function(tab, g) {
            ## g is list() when a category has no genes (sapply over nothing); the
            ## original %in% then counted 0
            g <- unlist(g)
            if (length(g) == 0) {
                return(0L)
            }
            hits <- tab[intersect(unique(g), names(tab))]
            sum(as.integer(hits))
        }
        geneStrings <- df.ref[, ref.gene.vec.id]
        catCounts <- vapply(seq_len(nrow(df.ref)), function(i) {
            gene.vector <- geneStrings[i]
            gene.vector <- unlist(strsplit(gene.vector, ";"))
            ## Remove numeric values if present e.g. gene_name(1.0)
            gene.vector <- sapply(gene.vector, function(x) unlist(strsplit(x, "\\("))[1])
            gene.vector <- as.vector(na.omit(gene.vector))
            gene.vector <- gene.vector[gene.vector != ""]
            a <- countIn(relTab, gene.vector)
            b <- countIn(relTabUp, gene.vector)
            if (a >= b) a else b
        }, integer(1))
        df.ref[, "cat_count"] <- as.numeric(catCounts)  # the column was numeric (double) before
        i <- nrow(df.ref)
    } else {
        ## Original row loop, kept for a table without rows (1:0 iterates over 1 and 0)
        for (i in 1:nrow(df.ref)) {
            gene.vector <- df.ref[i, ref.gene.vec.id]
            gene.vector <- unlist(strsplit(gene.vector, ";"))

            ## Remove numeric values if present e.g. gene_name(1.0)
            gene.vector <- sapply(gene.vector, function(x) unlist(strsplit(x, "\\("))[1])
            gene.vector <- as.vector(na.omit(gene.vector))
            gene.vector <- gene.vector[gene.vector != ""]
            ## relevant.genes: the template variable if it exists, otherwise reference.gene.vector (see top)
            a <- sum(relevant.genes %in% gene.vector)
            b <- sum(toupper(relevant.genes) %in% gene.vector)
            if (a >= b) {
                df.ref[i, "cat_count"] <- a
            } else {
                df.ref[i, "cat_count"] <- b
            }
        }
    }
    ## Outside the loop: runs once with the last i.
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
#' Create website parameter lines for a timecourse display
#'
#' @description
#' Builds the PHP parameter lines that describe the dataseries, colours,
#' timepoints and sample columns of a timecourse experiment for the project
#' website settings file. Part C (website/database) of the bulk RNA-seq workflow.
#'
#' @param df.design Data frame with columns `dataseries`, `dataseries_color`,
#'   `sample.group`, `sample.id` and `timepoint` (numeric).
#' @param display.median.string Character, default `"calculate_median"`. Value of
#'   `$display_median`; alternatively a column suffix such as `"_avg"`.
#' @return A character vector of PHP lines: header, `$datasets`,
#'   `$dataset_colors`, `$timepoint_array`, one `$<dataseries>` array per
#'   dataseries listing its sample groups, one `$<sample.group>` array per group
#'   listing `norm_counts_<sample.id>` columns, `$display_median` and an end
#'   marker.
#' @details
#' Rows are ordered by `timepoint`, `dataseries`, `sample.id`, `sample.group`
#' before the arrays are built, so the array order follows time.
#' @section Side effects:
#'   None.
#' @examples
#' \dontrun{
#' tc.lines <- create.timecourse.cat.lines(
#'     df.design = Obio@dfDesign,
#'     display.median.string = "calculate_median"
#' )
#' }
#' @seealso [create.GSEA.table()]
#' @family gene category functions
#' @export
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
    ## Order by time so arrays follow the timecourse.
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
#' Retrieve the genes of one reference category from the database
#'
#' @description
#' Looks up a gene category by `cat_id` in the reference-category database and
#' returns its gene symbols. Used in Part B (analysis) scripts, for example to
#' highlight category genes in heatmaps or plots.
#'
#' @param cat_id Character, default `"mysigdb_c5_MF__127"`. Category ID; the
#'   table name is the part before `__`.
#' @param dbname Character, default `"reference_categories_db_new"`.
#' @param user Character, default `"boeings"`. MySQL user.
#' @param password Character, default `""`. MySQL password.
#' @param host Character, default `"www.biologic-db.org"`.
#' @param port Numeric, default `6008`.
#' @param gene.symbol Character, default `"mgi_symbol"`. Gene column to return
#'   (`hgnc_symbol` or `mgi_symbol`).
#' @param print.cat.name Logical, default `TRUE`. Print the category name and ID.
#' @return A character vector of unique gene symbols (empty and `NA` entries
#'   removed). Any `(value)` suffixes stored with the symbols are kept.
#' @details
#' Two queries (`cat_id, cat_name`, then the gene column) are built by pasting
#' the arguments into SQL; `cat_id` and `gene.symbol` must be trusted values.
#' @section Side effects:
#'   Opens and closes two MySQL connections (read-only). Attaches RMySQL with
#'   `library()`. Prints the category name/ID if `print.cat.name`.
#' @examples
#' \dontrun{
#' genes <- retrieve.gene.category.from.db(
#'     cat_id = "ag_lab_categories__10",
#'     password = db.pwd,
#'     user = db.user,
#'     gene.symbol = "hgnc_symbol"
#' )
#' }
#' @seealso [import.db.table.from.db()], [add.category.to.lab.reference.table.hs()]
#' @family gene category functions
#' @export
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

    ## Table name is the cat_id prefix before '__'.
    table <- unlist(
        strsplit(
            cat_id, "__"
        )
    )[1]

    ## Query category name ##
    drv <- RMySQL::MySQL()

    ## SQL built by pasting arguments: inputs must be trusted.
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
#' Add or update a gene category in a lab reference-category table
#'
#' @description
#' Converts a gene list to human and mouse symbols (NCBI HomoloGene), then
#' inserts it as a new category, or updates the category of the same name, in a
#' lab category table of the reference-category database, and optionally adds a
#' category description. Part C (database) / scripts helper.
#'
#' @param host Character, default `"www.biologic-db.org"`.
#' @param port Numeric, default `6008`.
#' @param pwd Character. MySQL password used for most connections. Default is
#'   the global variable `db.pwd`.
#' @param user Character, default `"boeings"`.
#' @param cat.ref.db Character, default `"reference_categories_db_new"`.
#' @param cat.ref.db.table Character, default `"cs_lab_categories"`. Target
#'   table; created `LIKE ag_lab_categories` if it does not exist.
#' @param gene.vector Character vector of gene symbols. Default is the global
#'   variable `gene.vec`.
#' @param gene.id Character, default `"hgnc_symbol"`. Type of `gene.vector`:
#'   `"hgnc_symbol"` or `"mgi_symbol"`.
#' @param mm.hs.conversion.file Character. Path to the NCBI HomoloGene
#'   `homologene.data` file. The default is a hardcoded Windows path that must
#'   be replaced.
#' @param cat_name Character. Category name; an existing category with this
#'   name is updated. Default `"lung_cancer_late_subclonal_driver_genes"`.
#' @param cat_type Character, default `"cs_lab"`.
#' @param data_source Character, default `"Swanton lab"`.
#' @param comments_1 Character, default `""`. If `""`, set to
#'   `category.description.php?cat_id=<cat_id>` and a description row is added.
#' @param comments_2 Character, default `""`.
#' @param new.lab.category.table Logical, default `FALSE`. Keep `FALSE`: the
#'   table is created automatically (`CREATE TABLE ... LIKE ag_lab_categories`)
#'   when it does not exist. `TRUE` drops the table before the insert, so the
#'   insert cannot succeed (it was retried forever; since 0.1.0 the function
#'   stops after 10 attempts).
#' @param cat.description.db Character, default `"internal_categories"`.
#' @param cat.description.db.table Character, default `"category_description"`.
#' @param cat.description.text Character. Description inserted into the
#'   description table.
#' @param lab.name Character, default `"Swanton"`. Value of the `lab` column in
#'   the description table.
#' @param replaceExistingCatName Logical, default `TRUE`. Not used; an existing
#'   category of the same name is always updated.
#' @return The `cat_id` (character, `<cat.ref.db.table>__<n>`) of the added or
#'   updated category.
#' @details
#' * Genes: `NA`/empty removed, unique; symbols of the other species are added
#'   from HomoloGene (taxon 9606 / 10090); stored as `;a;b;c;` strings.
#' * `cat_item_size` is the number of input genes.
#' * New categories get `cat_id` = max existing numeric suffix + 1 and
#'   `row_names` = `MAX(row_names)` + 1.
#' * The column layout is read from table `js_lab_categories`.
#' * SQL is built by pasting values; values containing `'` break the query.
#' @section Side effects:
#'   * Database: may `CREATE TABLE`, `DROP TABLE` (if `new.lab.category.table`),
#'     `INSERT` or `UPDATE` one row in `cat.ref.db.table`, `ALTER TABLE`
#'     (keys/types) and `INSERT` into `cat.description.db.table`.
#'   * Calls [killDbConnections()], closing all open MySQL connections.
#'   * A failed upload is retried up to 10 times with a growing pause, then the
#'     function stops (it retried forever before 0.1.0).
#'   * Reads the global variable `db.pwd` (first connections) and, through the
#'     defaults, `gene.vec`. Attaches RMySQL; prints a message.
#' @note Requires the global variable `db.pwd` even when `pwd` is supplied.
#' @examples
#' \dontrun{
#' cat_id <- add.category.to.lab.reference.table.hs(
#'     pwd = db.pwd,
#'     user = db.user,
#'     cat.ref.db.table = "ag_lab_categories",
#'     gene.vector = c("VAV1", "RAC2", "ZAP70"),
#'     gene.id = "hgnc_symbol",
#'     mm.hs.conversion.file = "/camp/stp/babs/working/boeings/Projects/reference_data/homologene.data.txt",
#'     cat_name = "my_signature_genes",
#'     cat_type = "ag_lab",
#'     data_source = "Tybulewicz lab",
#'     cat.description.text = "Example signature",
#'     lab.name = "Tybulewicz"
#' )
#' }
#' @seealso [retrieve.gene.category.from.db()], [msigdb.gmt2refDB()],
#'   [killDbConnections()]
#' @family gene category functions
#' @export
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
    ## HomoloGene: map human (9606) and mouse (10090) symbols via the HomoloGene group ID.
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

    ## Builds a one-column data frame named after gene.id.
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
    ## Category size = number of input genes (before ortholog mapping).
    cat_item_size <- length(gene.vector)

    ############################################################################
    ## Determine if cat exists                                                ##
    query <- paste0(
        "SELECT * FROM information_schema.tables WHERE table_schema = '", cat.ref.db, "' AND table_name = '", cat.ref.db.table, "' LIMIT 1;"
    )

    dbDB <- DBI::dbConnect(
        drv = RMySQL::MySQL(),
        user = user,
        ## NOTE: global db.pwd, not the pwd argument (later connections use pwd).
        password = db.pwd,
        host = host,
        port = port,
        dbname = cat.ref.db
    )

    dfTest <- DBI::dbGetQuery(dbDB, query)


    ## Create the lab table from the ag_lab_categories template if it is missing; otherwise the check query is re-run.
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

    ## Existing category of the same name: update in place; otherwise allocate the next cat_id.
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
    ## Empty query: used only to obtain the column layout.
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
    nTry <- 0
    ## Retry on error (with back-off); stop after 10 failed attempts instead of
    ## retrying a persistent error (e.g. a quote in cat_name) forever.
    while (!uploaded) {
        nTry <- nTry + 1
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
                if (nTry >= 10) {
                    stop("Upload of category '", cat_name, "' failed after 10 attempts: ", conditionMessage(e), call. = FALSE)
                }
                Sys.sleep(min(2^(nTry - 1), 30))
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
#' Upload a GMT gene-set file to a reference-category database table
#'
#' @description
#' Converts a GMT gene-set table (e.g. from MSigDB) to the reference-category
#' table format, adding human and mouse symbols via NCBI HomoloGene, and
#' appends it to (or replaces) a table in the reference database. Part C
#' (database) maintenance function.
#'
#' @param df.gmt Data frame of a GMT file read with `header = FALSE`: column 1 =
#'   category name, column 2 = description/URL, columns 3+ = genes (optionally
#'   `gene,value`). The default is a placeholder string containing example code.
#' @param host Character, default `"www.biologic-db.org"`.
#' @param port Numeric MySQL port. The default `port` refers to itself and
#'   errors unless the argument is supplied.
#' @param db.user Character, default `"boeings"`.
#' @param pwd Character. Not used; the body reads the global variable `db.pwd`.
#'   Default `"pwd"`.
#' @param ref.db Character. Target database. Default `"reference_database"` is a
#'   placeholder.
#' @param ref.db.table Character. Target table. Default is a placeholder.
#' @param cat_type Character, default `"mysigdb_c5"`.
#' @param data_source Character, default `"Broad Institute"`.
#' @param keep.gene.values Logical, default `FALSE`. Not used; values are kept
#'   whenever the first gene of a set carries one.
#' @param gene.id Character, default `"hgnc_symbol"`. Species of the GMT
#'   symbols: `"hgnc_symbol"` or `"mgi_symbol"`.
#' @param create.new.table Logical, default `FALSE`. If `TRUE`, drop and
#'   re-create the table, numbering from 1, and set keys/column types.
#' @param mm.hs.conversion.file Character. Path to NCBI `homologene.data`. The
#'   default is a hardcoded Windows path that must be replaced.
#' @return The value of the final `dbDisconnect()` call (`TRUE` on success);
#'   `NULL` early if `gene.id` is invalid. The useful output is the uploaded
#'   table with columns `hgnc_symbol`, `mgi_symbol`, `cat_id`
#'   (`<ref.db.table>__<n>`), `cat_name`, `cat_type`, `data_source`,
#'   `comments_1`, `comments_2`, `cat_item_size`, `row_names`.
#' @details
#' * When appending, `cat_id` numbering and `row_names` continue from the
#'   existing maxima.
#' * Gene strings are stored as `;a;b;` or `;a(1.2);b(0.5);` when values exist.
#' * `cat_item_size` is the number of unique input genes of the set.
#' @section Side effects:
#'   * Database: reads `SHOW TABLES`, may `DROP TABLE`, appends rows with
#'     `dbWriteTable()`, and runs `ALTER TABLE` statements when
#'     `create.new.table`.
#'   * Reads the global variable `db.pwd`. Attaches RMySQL; prints progress
#'     every 1000 categories.
#' @note Requires the global variable `db.pwd`.
#' @examples
#' \dontrun{
#' df.gmt <- read.delim("h.all.v7.symbols.gmt", header = FALSE, sep = "\t",
#'     stringsAsFactors = FALSE)
#' msigdb.gmt2refDB(
#'     df.gmt = df.gmt,
#'     port = 6008,
#'     db.user = db.user,
#'     ref.db = "reference_categories_db_new",
#'     ref.db.table = "mysigdb_h_hallmarks",
#'     cat_type = "mysigdb_h",
#'     gene.id = "hgnc_symbol",
#'     create.new.table = TRUE,
#'     mm.hs.conversion.file = "/camp/stp/babs/working/boeings/Projects/reference_data/homologene.data.txt"
#' )
#' }
#' @seealso [add.category.to.lab.reference.table.hs()], [dbcat2gmt()]
#' @family gene category functions
#' @export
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
    ## GMT: col 1 name, col 2 description, cols 3+ genes.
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
        ## NOTE: global db.pwd; the pwd argument is not used.
        password = db.pwd,
        host = host,
        port = port,
        dbname = ref.db
    )
    tables <- as.vector(dbGetQuery(dbDB, paste0("SHOW TABLES IN ", ref.db))[, 1])

    ## New table: number from 1; otherwise continue cat_id and row_names.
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
        ## Optional numeric value after a comma (gene,value).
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
            ## NOTE: filters on mgi_symbol; hgnc_symbol was probably intended.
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
