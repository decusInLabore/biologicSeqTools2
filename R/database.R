## End: (7c) Create Excel output tables                                      ##
###############################################################################

###############################################################################
## Kill connections                                                          ##


#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
killDbConnections <- function() {
    library(RMySQL)
    all_cons <- dbListConnections(MySQL())
    print(all_cons)
    for (con in all_cons) {
        res <- dbDisconnect(con)
    }
    # print(paste(length(all_cons), " connections killed."))
}
##                                                                           ##
###############################################################################


#' @title inferDBcategories
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
###############################################################################
## Function inferDBcategories                                                ##

inferDBcategories <- function(
  dfData
) {
    dbCatList <- list()

    for (i in 1:ncol(dfData)) {
        classLabel <- ""
        maxStringLength <- max(nchar(as.character(dfData[, i])), na.rm = T) + 2

        if (is.numeric(dfData[, i])) {
            if (is.integer(dfData[, i])) {
                if (maxStringLength <= 8) {
                    classLabel <- "INT(8) NULL DEFAULT NULL"
                } else {
                    classLabel <- "BIGINT(8) NULL DEFAULT NULL"
                }
            } else {
                if (max(dfData[, i], na.rm = T) <= 1) {
                    classLabel <- "DECIMAL(6,5) NULL DEFAULT NULL"
                } else if (max(dfData[, i], na.rm = T) <= 1000) {
                    classLabel <- "DECIMAL(6,3) NULL DEFAULT NULL"
                } else if (max(dfData[, i], na.rm = T) <= 10000) {
                    classLabel <- "DECIMAL(6,1) NULL DEFAULT NULL"
                } else {
                    classLabel <- "DECIMAL(9,1) NULL DEFAULT NULL"
                }
            }
        } else {
            ## Running as character
            classLabel <- "VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci"
            if (maxStringLength < 100) {
                classLabel <- "VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 50) {
                classLabel <- "VARCHAR(50) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 10) {
                classLabel <- "VARCHAR(10) CHARACTER SET utf8 COLLATE utf8_general_ci"
            }
        }

        pos <- grep(classLabel, names(dbCatList), fixed = TRUE)
        if (length(pos) > 0) {
            dbCatList[[classLabel]] <- c(dbCatList[[classLabel]], paste0("^", names(dfData)[i], "$"))
        } else {
            dbCatList[[classLabel]] <- paste0("^", names(dfData)[i], "$")
        }
    }


    ## Make sure row_names is prsent ##
    classLabel <- "BIGINT(8) NULL DEFAULT NULL"
    pos <- grep(classLabel, names(dbCatList), fixed = TRUE)
    if (length(pos) > 0) {
        dbCatList[[classLabel]] <- c(dbCatList[[classLabel]], paste0("^row_names$"))
    } else {
        dbCatList[[classLabel]] <- paste0("^row_names$")
    }

    return(dbCatList)
}

## EOF inferDB category                                                      ##
###############################################################################

###############################################################################
# Function upload pca.table.to.db()                                           #
###############################################################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
upload.pca.table.to.db <- function(
  df.pca,
  host = "www.biologic-db.org",
  port = 6008,
  prim.data.db = "vtl_data",
  password = "",
  db.user = "boeings",
  PCAdbTableName = "P79_VTL_ES_PCA"
) {
    # Create color pallets
    if (length(grep("sample_group_color", names(df.pca))) == 0) {
        sample.group.vec <- names(df.pca)[grep("sample_group", names(df.pca))]
        sample.group.color.vec <- gsub("sample_group", "sample_group_colors", sample.group.vec)
        for (i in 1:length(sample.group.vec)) {
            group.size <- length(unique(df.pca[, sample.group.vec[i]]))
            # library(RColorBrewer)
            # selcol <- colorRampPalette(brewer.pal(9,"YlOrBr"))
            library(scales)
            group.cols <- hue_pal()(group.size)
            assign(sample.group.color.vec[i], group.cols)
            assign(sample.group.vec[i], unique(df.pca[, sample.group.vec[i]]))
            df.col.pca <- data.frame(get(sample.group.vec[i]), get(sample.group.color.vec[i]))
            names(df.col.pca) <- c(sample.group.vec[i], sample.group.color.vec[i])
            df.pca <- merge(
                df.pca,
                df.col.pca,
                by.x = sample.group.vec[i],
                by.y = sample.group.vec[i],
                all = TRUE
            )
        }
    }
    # Adjust pca column names if neceessary
    if (length(grep("^pca", names(df.pca))) > 0) {
        names(df.pca) <- gsub("^pca", "PC", names(df.pca))
    }

    if (length(grep("^PCA", names(df.pca))) > 0) {
        gsub("^PCA", "PC", names(df.pca))
    }

    library(RMySQL)
    # df.pca should contain three columns: sample_name, sample.group, sample.group_color, pca1, pca2, ..., pcaN
    df.pca[["row_names"]] <- 1:nrow(df.pca)

    dbDB <- dbConnect(
        drv = RMySQL::MySQL(),
        user = db.user,
        password = password,
        host = host,
        port = port
    )
    dbGetQuery(dbDB, paste("CREATE DATABASE IF NOT EXISTS ", prim.data.db, sep = ""))
    dbDB <- dbConnect(drv = RMySQL::MySQL(), user = db.user, password = db.pwd, dbname = prim.data.db, host = host, port = port)
    dbGetQuery(dbDB, paste("DROP TABLE IF EXISTS ", PCAdbTableName, sep = ""))
    dbWriteTable(dbDB, PCAdbTableName, df.pca, row.names = FALSE)

    dbDB <- dbConnect(
        drv = RMySQL::MySQL(),
        user = db.user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db
    )
    dbGetQuery(dbDB, paste("ALTER TABLE `", PCAdbTableName, "` ADD UNIQUE(`row_names`)", sep = ""))
    dbGetQuery(dbDB, paste("ALTER TABLE `", PCAdbTableName, "` ADD PRIMARY KEY(`row_names`)", sep = ""))
    dbGetQuery(dbDB, paste0(
        "ALTER TABLE `",
        PCAdbTableName,
        "` CHANGE `sample_id` `sample_id` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci"
    ))

    # Assign sample group and sample group color columns
    var.char.50.cols <- names(df.pca)[grep("sample_group", names(df.pca))]
    if (length(var.char.50.cols) > 0) {
        for (i in 1:length(var.char.50.cols)) {
            dbGetQuery(dbDB, paste0(
                "ALTER TABLE `",
                PCAdbTableName,
                "` CHANGE `",
                var.char.50.cols[i],
                "` `",
                var.char.50.cols[i],
                "` VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci"
            ))
        }
    }

    dec.6.3.cols <- names(df.pca)[grep("^PC", names(df.pca))]
    for (i in 1:length(dec.6.3.cols)) {
        dbGetQuery(dbDB, paste0("ALTER TABLE ", PCAdbTableName, "
                                CHANGE `", dec.6.3.cols[i], "` `", dec.6.3.cols[i], "` DECIMAL(6,3) NULL DEFAULT NULL"))
    }
}

## End of function                                                           ##
###############################################################################

###############################################################################
# (19) upload.datatable.to.database()
###############################################################################

## Indexing of gene name column
# CREATE INDEX idx_mgi_symbol ON p268_rna_seq_table(mgi_symbol)
#' @title upload.datatable.to.database
#'
#' @param host URL or IP address of the database server. NULL if mode is SQLite
#' @param user database user name. Needs privileges for INSERT, DELETE, DROP and SELECT
#' @param password database password
#' @param prim.data.db primary database name
#' @param dbTableName Name of the database table to upload
#' @param df.data data.frame to upload to the database
#' @param db.col.parameter.list This list specifies the category for a database column. This ideally is filled using the function inferDbColumns(dbTableName)
#' @param increment = 5000,
#' @param new.table = FALSE,
#' @param first.row.name.index = 1,
#' @param startOnlyWithConnectionCount1 = FALSE,
#' @param cols2Index = NULL,
#' @param mode = "MySQL"
#'
#' @description mode options: SQLite, MySQL
#' @keywords MySQL SQLite Upload Database
#' @import RMySQL RSQLite DBI
#' @export
#'
#'

# 2021-08-1 Added sqlite options #

upload.datatable.to.database <- function(
  host = NULL,
  port = 6008,
  user = NULL,
  password = NULL,
  prim.data.db = "project.database",
  dbTableName = "rnaseqdbTableName",
  df.data = "df.data.to.upload",
  db.col.parameter.list = list(
      "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
      "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSG", "ENSMUSG", "hgnc_symbol", "mgi_symbol", "uniprot", "entrezgene", "display_ptm", "^sequence_window", "p_site_env", "for_GSEA_gene_chip", "associated_gene_name", "gene_type"),
      "VARCHAR(1) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ppos", "amino_acid", "charge", "known_site"),
      "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
      "INT(8) NULL DEFAULT NULL" = c("row_id", "cluster_order", "cluster_id", "count_cut_off", "^position$", "raw_counts"),
      "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "NES", "logFC", "lg2_avg", "intensity", "^int", "iBAQ", "^localization_prob$"),
      "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue", "^pep$")
  ),
  increment = 5000,
  new.table = FALSE,
  first.row.name.index = 1,
  startOnlyWithConnectionCount1 = FALSE,
  cols2Index = NULL,
  indexName = NULL,
  mode = "MySQL",
  addRowNamesColumn = TRUE
) {
    if (sum(nchar(names(df.data)) > 64) > 0) {
        print("Table names clipped to 64 characters.")
        names(df.data) <- substr(names(df.data), 1, 64)
    }


    if (startOnlyWithConnectionCount1) {
        ## helper function ##
        getConnectonCount <- function(user = "user",
                                      password = "password",
                                      dbname = "prim.data.db",
                                      host = "host",
                                      port = 6008) {
            if (mode == "SQLite") {
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite()
                )
            } else {
                dbDB <- DBI::dbConnect(
                    drv = RMySQL::MySQL(),
                    user = user,
                    password = password,
                    host = host,
                    port = port
                )
            }


            connectionCount <- as.numeric(
                DBI::dbGetQuery(
                    dbDB,
                    "SELECT COUNT(1) ConnectionCount, user FROM information_schema.processlist WHERE user <> 'system user' AND user = 'boeingS' GROUP BY user;"
                )$ConnectionCount
            )

            DBI::dbDisconnect(dbDB)

            return(connectionCount)
        }

        connectionCount <- getConnectonCount(
            user = user,
            password = password,
            dbname = prim.data.db,
            host = host,
            port = port
        )

        while (connectionCount > 2) {
            print(paste(connectionCount, "connections open. Sleep 30 seconds and try again."))

            Sys.sleep(30)


            connectionCount <- getConnectonCount(
                user = user,
                password = password,
                dbname = prim.data.db,
                host = host,
                port = port
            )
        }
    }

    ## Uploading of data frame to database. Happens only if all columns are defined ##
    # library(RMySQL)
    ## Connect to MySQL to check existence of database ##
    if (mode == "SQLite") {
        prim.data.dbPath <- unlist(strsplit(prim.data.db, "/"))[1:(length(unlist(strsplit(prim.data.db, "/"))) - 1)]
        prim.data.dbPath <- paste0(prim.data.dbPath, collapse = "/")

        if (!dir.exists(prim.data.dbPath)) {
            dir.create(prim.data.dbPath, recursive = T)
        }

        dbDB <- DBI::dbConnect(
            drv = RSQLite::SQLite(),
            dbname = prim.data.db
        )
    } else {
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            # dbname=prim.data.db,
            new.table = TRUE
        )

        ## Create the database if it does not exist already##
        res <- DBI::dbGetQuery(
            dbDB,
            paste(
                "CREATE DATABASE IF NOT EXISTS ",
                prim.data.db,
                sep = ""
            )
        )
    }


    RMySQL::dbDisconnect(dbDB)

    ## Ensure that df.data has a row_names column ##
    if (addRowNamesColumn) {
        df.data[["row_names"]] <- first.row.name.index:(first.row.name.index + nrow(df.data) - 1)
    }

    ## Check if all columns are assigned in db.col.parameter.list ##
    all.col.string.vec <- as.vector(do.call("c", db.col.parameter.list))

    ## Create a vector that contains all col names that contain at least in part the string in all.cols.vec

    ###############################################################################
    ## Function start                                                            ##
    get.all.col.names.with.these.strings <- function(all.col.string.vec) {
        all.assigned.cols <- vector(mode = "character", length = 0)
        for (i in 1:length(all.col.string.vec)) {
            pos <- grep(all.col.string.vec[i], names(df.data))
            if (length(pos) > 0) {
                all.assigned.cols <- append(all.assigned.cols, names(df.data)[pos])
            }
        }
        return(all.assigned.cols)
    }

    ## End of function                                                           ##
    ###############################################################################
    all.assigned.cols <- get.all.col.names.with.these.strings(all.col.string.vec)

    ## Ensure that all database columns are assigned ##
    not.assigned <- names(df.data)[!(names(df.data) %in% all.assigned.cols)]

    if (length(not.assigned) == 0) {
        print("All database columns are defined. Uploading to database...")
    } else {
        print(
            paste0(
                "The following database columns have not been defined: ",
                paste(not.assigned,
                    collapse = ", "
                ),
                ". Datatable completed."
            )
        )
        stop(not.assigned)
    }


    ## Establish connection ##
    if (mode == "SQLite") {
        dbDB <- DBI::dbConnect(
            drv = RSQLite::SQLite(),
            dbname = prim.data.db
        )
    } else {
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = prim.data.db
        )
    }


    ## Remove all tables with the same name from db ##
    if (new.table) {
        res <- DBI::dbExecute(
            dbDB,
            paste(
                "DROP TABLE IF EXISTS ",
                dbTableName,
                sep = ""
            )
        )
        RMySQL::dbDisconnect(dbDB)
    }

    ## Upload up to increment rows in one go ##
    iter <- nrow(df.data) %/% increment
    if (nrow(df.data) %% increment != 0) {
        iter <- iter + 1
    }

    totalRows <- nrow(df.data)

    for (i in 1:iter) {
        if (nrow(df.data) > increment) {
            limit <- increment
        } else {
            limit <- nrow(df.data)
        }
        df.temp <- df.data[1:limit, ]
        df.data <- df.data[(increment + 1):nrow(df.data), ]

        uploaded <- FALSE
        while (!uploaded) {
            tryCatch(
                {
                    biologicSeqTools2::killDbConnections()

                    ## Establish connection ##
                    if (mode == "SQLite") {
                        dbDB <- DBI::dbConnect(
                            drv = RSQLite::SQLite(),
                            dbname = prim.data.db
                        )
                    } else {
                        dbDB <- DBI::dbConnect(
                            drv = RMySQL::MySQL(),
                            user = user,
                            password = password,
                            host = host,
                            port = port,
                            dbname = prim.data.db
                        )
                    }


                    ## Upload new dataframe to database ##
                    res <- DBI::dbWriteTable(
                        dbDB,
                        dbTableName,
                        df.temp,
                        row.names = FALSE,
                        append = TRUE,
                        overwrite = FALSE
                    )

                    RMySQL::dbDisconnect(dbDB)
                    uploaded <- TRUE
                    # dbDisconnect(dbDB)
                },
                error = function(e) {
                    cat("Upload errror :", conditionMessage(e), "\n")
                }
            )
        }

        print(paste0(i * increment, " rows out of ", totalRows, " processed..."))
        ## Connect to database for dbtable upload  ##
    }

    print("Processing successfully completed")
    ####################################################
    ## Function alterDBtable
    alterDBtable <- function(cmd.string = "mysql command",
                             user = "user",
                             password = "password",
                             dbname = "prim.data.db",
                             host = "host",
                             port = 6008) {
        ## Establish connection ##
        if (mode == "SQLite") {
            dbDB <- DBI::dbConnect(
                drv = RSQLite::SQLite(),
                dbname = prim.data.db
            )
        } else {
            dbDB <- DBI::dbConnect(
                drv = RMySQL::MySQL(),
                user = user,
                password = password,
                host = host,
                port = port,
                dbname = prim.data.db
            )
        }


        tryCatch(
            {
                DBI::dbExecute(
                    dbDB,
                    cmd.string
                )
            },
            error = function(e) {
                paste0("Alter not executed. cmd.vector[", i, "]")
            }
        )

        RMySQL::dbDisconnect(dbDB)
    }

    ## End of function ##
    ######################
    mysql.cmd <- ""
    if (new.table) {
        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD UNIQUE(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = dbname,
            host = host,
            port = port
        )

        ## Describe key columns in database table ##
        mysql.cmd <- paste(
            "ALTER TABLE `",
            dbTableName,
            "` ADD UNIQUE(`row_names`)",
            sep = ""
        )


        alterDBtable(
            cmd.string = paste(
                "ALTER TABLE `",
                dbTableName,
                "` ADD PRIMARY KEY(`row_names`)",
                sep = ""
            ),
            user = user,
            password = password,
            dbname = dbname,
            host = host,
            port = port
        )


        ###############################################################################
        ## Characterize and define secondary database columns                        ##
        for (i in 1:length(db.col.parameter.list)) {
            descriptor <- names(db.col.parameter.list[i])
            cols.in.class <-
                get.all.col.names.with.these.strings(db.col.parameter.list[[i]])

            if (length(cols.in.class) > 0) {
                print(
                    paste0(
                        "Assigned ",
                        paste0(cols.in.class, collapse = ", "),
                        " as ",
                        descriptor, "."
                    )
                )

                ## Assign column names to MySQL class ##
                alteration.string <-
                    paste0("ALTER TABLE ", dbTableName, " ")
                for (j in 1:length(cols.in.class)) {
                    alteration.string <- paste0(
                        alteration.string,
                        paste0(
                            "CHANGE `", cols.in.class[j], "` `", cols.in.class[j], "` ", descriptor, ", "
                        )
                    )
                }
                ## Remove last comma from string
                alteration.string <-
                    substr(alteration.string, 1, (nchar(alteration.string) - 2))

                ## Carry out alteration
                ## Connect to database for dbtable upload  ##
                ## Connection is repated to avoid loss of a short lived connection.
                alterDBtable(
                    cmd.string = alteration.string,
                    user = user,
                    password = password,
                    dbname = dbname,
                    host = host,
                    port = port
                )
            }
            # print(alteration.string)
            mysql.cmd <- append(
                mysql.cmd,
                alteration.string
            )

            # dbGetQuery(dbDB,
            #           alteration.string)
        }
    }
    ## End characterize and define secondary database columns                  ##
    #############################################################################
    ## Add index based on row namems ##

    if (length(cols2Index) > 0) {
        for (i in 1:length(cols2Index)) {
            print("...indexing...")


            ## Get all existing indixes
            if (mode == "SQLite") {
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite(),
                    dbname = prim.data.db
                )

                ## get all existing indeces
                listCmd <- paste0(
                    "SELECT name FROM sqlite_master WHERE type = 'index';"
                )

                indexVec <- as.vector(DBI::dbGetQuery(
                    dbDB,
                    listCmd
                )[, 1])
            }

            if (!is.null(indexName)) {
                if (!is.na(indexName[i])) {
                    indexCmdName <- indexName[i]
                } else {
                    indexCmdName <- paste0("idx_", cols2Index[i])
                }
            } else {
                indexCmdName <- paste0("idx_", cols2Index[i])
            }


            if (mode == "SQLite") {
                while (sum(indexCmdName %in% indexVec) > 0) {
                    indexCmdName <- paste0(indexCmdName, sample(9, 1))
                }
            }

            cmd.string <- paste0("CREATE INDEX ", indexCmdName, " ON ", dbTableName, " (", cols2Index[i], ")")


            ## Establish connection ##
            if (mode == "SQLite") {
                dbDB <- DBI::dbConnect(
                    drv = RSQLite::SQLite(),
                    dbname = prim.data.db
                )

                ## get all existing indeces
                listCmd <- paste0(
                    "SELECT name FROM sqlite_master WHERE type = 'index';"
                )

                indexVec <- DBI::dbGetQuery(
                    dbDB,
                    listCmd
                )
            } else {
                dbDB <- DBI::dbConnect(
                    drv = RMySQL::MySQL(),
                    user = user,
                    password = password,
                    host = host,
                    port = port,
                    dbname = prim.data.db
                )
            }


            tryCatch(
                {
                    DBI::dbExecute(
                        dbDB,
                        cmd.string
                    )
                },
                error = function(e) {
                    stop(paste0("Database table not uploaded. Problem adding index ", cols2Index[i], "."))
                }
            )

            DBI::dbDisconnect(dbDB)

            print(paste0("Datatable ", dbTableName, " successfully uploaded and column(s) ", paste(cols2Index, collapse = " "), " indexed."))
        }
    }
    return(mysql.cmd)
}


# RENAME TABLE p131_rna_seq_table_part_1 TO p131_rna_seq_table
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_2;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_3;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_4;
# INSERT INTO p131_rna_seq_table SELECT * FROM p131_rna_seq_table_part_5;

# DROP TABLE p131_rna_seq_table_part_2;
# DROP TABLE p131_rna_seq_table_part_3;
# DROP TABLE p131_rna_seq_table_part_4;
# DROP TABLE p131_rna_seq_table_part_5;

## End of function                                                           ##
###############################################################################

###################################
# (17) Load datatable from database#
###################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
import.db.table.from.db <- function(dbtable = "interpro_categori",
                                    dbname = "reference_categories_db_new",
                                    user = "boeings",
                                    password = "",
                                    host = "www.biologic-db.org",
                                    port = 6008) {
    ## Helper function ##
    oldw <- getOption("warn")
    options(warn = -1)


    ## End helper function ##


    library(RMySQL)
    ## Create connection
    dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
    ## Get number of expected rows from query ##
    nrows.to.download <- dbGetQuery(dbDB, paste0("SELECT COUNT(*) FROM ", dbtable))


    dbDisconnect(dbDB)
    download <- TRUE
    i <- 1
    while (download) {
        dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
        out <- tryCatch(
            {
                df.data <- dbGetQuery(dbDB, paste0("SELECT DISTINCT * FROM ", dbtable))
            },
            error = function() {
                message("Database error")
                # Choose a return value in case of error
            }
        )

        dbDisconnect(dbDB)
        if (nrow(df.data) == nrows.to.download) {
            download <- FALSE
            print(paste0(nrow(df.data), " of ", nrows.to.download, " rows downloaded."))
        } else {
            print(paste0("Expected: ", nrows.to.download, ". Downloaded: ", nrow(df.data), ". "))
            print(paste0("Download failed for the ", i, " time. Try again..."))
            i <- i + 1
        }
    }
    options(warn = oldw)
    return(df.data)
}

## End of function                                                           ##
###############################################################################

###############################################################################
## (2B) createSettingsFile()                                                 ##

# createSettingsFile <- function(
#     df.data = 'database.table',
#     sample.order = "names(database.table)[grep('norm_counts', names(databse.table))]", #set to "" to go with default sorting
#     heatmapSampleOrder = "lg2_avg vec",
#     sample.names = "", # default is sample.order
#     count.sample.colors = 'rainbow(length(sample.order))',
#     ptm.colum = "display_ptm",
#     count.table.headline = "PTM ratio H/L counts for all samples",
#     count.table.sidelabel = "Counts",
#     venn.slider.selector.strings = 'c("contrast_x_logFC", "constrast_x_padj")',
#     plot.selection.strings = 'c(
#     "_logFC",
#     "_PCA_",
#     "_lg10p"
# )',
#     webSiteDir = "/camp/stp/babs/working/boeings/Stefan/protocol_files/github/biologic/src/experiments",
#     upper_heatmap_limit = 3,
#     lower_heatmap_limit = -3,
#     heamap.headline.text = "heamap.headline.text",
#     project_id = "project_id",
#     primDataTable = "p123_rna_seq_table"
#     ){
#     if (sample.order[1] == "" | is.na(sample.order[1])){
#         sample.order <- sort(names(database.table)[grep("norm_counts_", names(database.table))])
#     }
#
#     if (count.sample.colors[1] == "" | is.na(count.sample.colors[1])){
#         count.sample.colors <- rainbow(length(sample.order))
#     }
#
#     if (sample.names[1] == "" | is.na(sample.names[1])){
#         sample.names <- gsub("norm_counts_", "", sample.order)
#         sample.names <- gsub("_", " ", sample.names)
#     }
#
#     settingsPhpVec <- c(
#         "<?php",
#         "",
#         "return array(",
#         "    'lab' => array(",
#         paste0("        'name' => '",labname," DB'"),
#         "    ),",
#         "",
#         "    /*",
#         "    * Experiment settings",
#         "    */",
#         paste0("    'data_db_name' => '",prim.data.db,"',"),
#         "    'data_db' => array(",
#         paste0("            'cat_table_name' => '",cat.ref.db.table,"'"),
#         "    ),",
#         "",
#         paste0("    'rnaseq_db_table' => '",primDataTable,"',"),
#         paste0("    'primary_gene_symbol' => '",gene.id.column,"',"),
#         paste0("    'ptm_display_column' => '",ptm.colum,"',"),
#         "",
#         "    'heatmap' => array(",
#         paste0("        'upper_limit' => ",upper_heatmap_limit,","),
#         paste0("        'lower_limit' => ",lower_heatmap_limit,","),
#         paste0("        'headline' => '",heamap.headline.text,"',"),
#         "        'pointer' => 'lg2(SILAC Ratio)'",
#         "    ),",
#         ""
#     )
#
#     ## Add sample array ##
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    'samples' => array("
#     )
#
#     for (i in 1:length(sample.order)){
#         settingsPhpVec <- c(
#             settingsPhpVec,
#             paste0("        '",sample.order[i],"' => array("),
#             paste0("            'color' => '",sample.colors[i],"',"),
#             paste0("            'name' => '",sample.names[i],"'"),
#             "        )"
#         )
#         if (i < length(sample.order)){
#             settingsPhpVec[length(settingsPhpVec)] <- paste0(
#                 settingsPhpVec[length(settingsPhpVec)], ","
#             )
#         }
#     }
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    ), // End samples array"
#     )
#
#     ## Done adding samples ##
#
#     ## Adding barchart parameters ##
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    // bar chart",
#         "    'count_table' => array(",
#         paste0("        'headline' => '", count.table.headline,"',"),
#         paste0("        'sidelabel' => '", count.table.sidelabel,"'"),
#         "    ),"
#     )
#     ## Done adding barchart parameters ##
#
#     ## Adding Venn section ##
#     if (heatmapSampleOrder[1] == ""){
#         heatmapSampleOrder <- names(df.data)[grep("lg2_avg", names(df.data))]
#     }
#
#     heatMapString <- paste(heatmapSampleOrder, collapse = "','")
#     heatMapString <- paste0("'", heatMapString,"'")
#
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    // Venn Diagram Parameters",
#         "    'venn' => array(",
#         paste0("        'experiments' => array(", heatMapString,"),"),
#         "",
#         "    'table' => array(",
#         "        'col_name_start' => 11,",
#         "        'low_highlight' => -1,",
#         "        'high_highlight' => 1",
#         "    ),",
#         "",
#         "    'selection' => array("
#     )
#
#     vennCols <- as.vector(NULL, mode = "character")
#     for (i in 1:length(venn.slider.selector.strings)){
#         vennCols <- c(
#             vennCols,
#             names(df.data)[grep(venn.slider.selector.strings[i], names(df.data))]
#         )
#     }
#
#     for (i in 1:length(vennCols)){
#         colMax <- ceiling(max(df.data[,vennCols[i]], na.rm = TRUE))
#         colMin <- floor(min(df.data[,vennCols[i]], na.rm = TRUE))
#
#         Vname <- vennCols[i]
#         Vname <- substr(Vname ,11,100)
#         Vname <- gsub("^_", "", Vname)
#         Vname <- gsub("_", " ", Vname)
#
#         if (is.numeric(colMax) & is.numeric(colMin)){
#             settingsPhpVec <- c(
#                 settingsPhpVec,
#                 paste0("        '",vennCols[i],"' => array("),
#                 paste0("            'name' => '",Vname,"',"),
#                 paste0("            'slider_min' => ", colMin,","),
#                 paste0("            'slider_max' => ", colMax,","),
#                 paste0("            'default_low' => ", colMin,","),
#                 paste0("            'default_high' => ", colMax,""),
#                 "        )"
#             )
#         }
#
#         if (i < length(vennCols)){
#             settingsPhpVec[length(settingsPhpVec)] <- paste0(
#                 settingsPhpVec[length(settingsPhpVec)], ","
#             )
#         }
#
#
#     }
#
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    )",  ## Done with venn array
#         "    )," ## Done with venn array
#     )
#     ## Done adding Venn section
#
#     ## Adding scatterplot ##
#     scatterCols <- as.vector(NULL, mode = "character")
#     for (i in 1:length(plot.selection.strings)){
#         scatterCols <- c(
#             scatterCols,
#             names(df.data)[grep(plot.selection.strings[i], names(df.data))]
#         )
#     }
#
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "    // Scatterplot Parameters",
#         "    'scatterplot' => array(",
#         "        'selection' => array("
#     )
#
#     for (i in 1:length(scatterCols)){
#         Sname <- scatterCols[i]
#         Sname <- substr(Sname ,11,100)
#         Sname <- gsub("^_", "", Sname)
#         Sname <- gsub("_", " ", Sname)
#
#         settingsPhpVec <- c(
#             settingsPhpVec,
#             paste0("            '",scatterCols[i],"' => array("),
#             paste0("                'name' => '",Sname,"'"),
#             "            )"
#         )
#
#         if (i < length(scatterCols)){
#             settingsPhpVec[length(settingsPhpVec)] <- paste0(
#                 settingsPhpVec[length(settingsPhpVec)], ","
#             )
#         }
#
#
#     }
#
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         "        )", # close scatterplot selection array
#         "    )", # close scatterplot  array
#         "//End scatterplot" # close scatterplot  array
#     )
#
#     ## Done adding scatterplot ##
#
#     ## End of file ##
#     settingsPhpVec <- c(
#         settingsPhpVec,
#         ");"
#     )
#
#     ###########################################################################
#     ## Create settings.php file                                              ##
#     setwd(webSiteDir)
#     if (!dir.exists(project_id)){
#         dir.create(project_id)
#     }
#
#
#     if (substr(webSiteDir, nchar(webSiteDir), nchar(webSiteDir)) != "/"){
#         webSiteDir <- paste0(
#             webSiteDir,
#             "/"
#         )
#     }
#
#     FN <- paste0(
#         webSiteDir,
#         project_id,
#         "/settings.php"
#     )
#
#     sink(FN)
#     for (i in 1:length(settingsPhpVec)){
#         cat(settingsPhpVec[i]); cat("\n")
#     }
#     sink()
#
#     ## Done creating settings.php file                                       ##
#     ###########################################################################
# }
#
# ## End: createSettingsFile()                                                 ##
# ###############################################################################

###############################################################################
## (47) listExistingProjects()                                              ##
#' @title listExistingProject
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
listExistingProjects <- function(
  user = "boeings",
  password = "",
  host = "www.biologic-db.org",
  port = 6008,
  dbname = "reference_categories_db_new",
  dbtable = "project_description_table"
) {
    library(RMySQL)
    dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
    ResVec <- sort(as.vector(dbGetQuery(dbDB, paste0("SELECT DISTINCT project_name FROM ", dbtable))[, 1]))
    dbDisconnect(dbDB)
    return(ResVec)
}

## End of function (47)                                                      ##
###############################################################################

###############################################################################
## (44) createNewProject                                                     ##
#' @title createNewProject
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
createNewProject <- function(
  dbname = "reference_categories_db_new",
  dbtable = "project_description_table",
  password = db.pwd,
  project_name = "G2 Cell Cycle Checkpoint",
  project_lab = ";Parker;",
  project_description = "This project investigates the influence of protein kinase C variants on the G2 cell cycle checkpoint."
) {
    # Retrieve list of existing projects
    dfProjectTable <- import.db.table.from.db(
        dbname = dbname,
        dbtable = dbtable,
        password = password
    )

    dfProjectTable$row_names <- NULL
    dfProjectTable <- unique(dfProjectTable)

    ## Make safety copy ##
    FN <- paste0(
        hpc.mount,
        "Projects/tybulewiczv/edina.schweighoffer/102_VTL_DEV_build_projectView/basedata/",
        project.code,
        "backupForProjectDescriptionTable.txt"
    )

    write.table(
        dfProjectTable,
        FN,
        row.names = FALSE,
        sep = "\t"
    )
    ## Add new row ##
    cols <- names(dfProjectTable)
    NewRow <- data.frame(t(unlist(sapply(cols, function(x) get(x)))))

    if (sum(!(names(NewRow) %in% names(dfProjectTable))) == 0) {
        dfProjectTable <- rbind(
            dfProjectTable,
            NewRow
        )
    }

    upload.datatable.to.database(
        host = host,
        port = 6008,
        user = db.user,
        password = db.pwd,
        prim.data.db = dbname,
        dbTableName = dbtable,
        df.data = dfProjectTable,
        db.col.parameter.list = list(
            "VARCHAR(50) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("project_lab"),
            "VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("project_name"),
            "TEXT CHARACTER SET utf8 COLLATE utf8_general_ci" = c("project_description"),
            "BIGINT(8) NULL DEFAULT NULL" = c("row_names")
        ),
        new.table = TRUE
    )
}

## Done adding new project                                                   ##
###############################################################################

###############################################################################
## (45) List project in projects table                                       ##
#' @title addProject2ProjectTable
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
addProject2ProjectTable <- function(
  dbname = "reference_categories_db_new",
  dbtable = "project_db_table",
  password = db.pwd,
  experiment_id = project_id,
  experiment_question = "Which genes are candidates for G2M checkpoint regulation?",
  experiment_description = "<b>RNAi screen</b> for genes that affect the G2M checkpoint",
  experiment_owner = ";Katharina Deiss;Nicola Longwood;",
  experiment_lab = paste0(";", labname, ";"),
  experiment_viewers = paste0(";", paste(user_ids, collapse = ";"), ";"),
  experiment_project = ";G2 Cell Cycle Checkpoint;",
  experiment_type = experiment.type,
  experiment_details = "Experimental details will follow here",
  experiment_x_coordinate = ";Screen;",
  experiment_x_coordinate_unit = "condition",
  experiment_link = paste0(
      "<a href='../",
      project_id,
      "/report.php' class='btn btn-success btn-lg' role='button'>Primary Data &raquo;</a>"
  ),
  experiment_title = ""
) {
    # Retrieve list of existing projects
    dfProjectTable <- import.db.table.from.db(
        dbname = "reference_categories_db_new",
        dbtable = "project_db_table",
        password = password
    )

    dfProjectTable <- dfProjectTable[dfProjectTable$experiment_id != "", ]
    dfProjectTable$row_names <- NULL

    ## Make safety copy ##
    FN <- paste0(
        hpc.mount,
        "Projects/tybulewiczv/edina.schweighoffer/102_VTL_DEV_build_projectView/basedata/",
        project.code,
        "backupForProjectTable.txt"
    )

    write.table(
        dfProjectTable,
        FN,
        row.names = FALSE,
        sep = "\t"
    )
    ## Add new row ##
    cols <- names(dfProjectTable)
    NewRow <- data.frame(t(unlist(sapply(cols, function(x) get(x)))))

    if (sum(!(names(NewRow) %in% names(dfProjectTable))) == 0) {
        dfProjectTable <- rbind(
            dfProjectTable,
            NewRow
        )
    }

    upload.datatable.to.database(
        host = host,
        port = 6008,
        user = db.user,
        password = db.pwd,
        prim.data.db = dbname,
        dbTableName = dbtable,
        df.data = dfProjectTable,
        db.col.parameter.list = list(
            "VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("experiment_"),
            "TEXT CHARACTER SET utf8 COLLATE utf8_general_ci" = c("experiment_description", "experiment_details"),
            "BIGINT(8) NULL DEFAULT NULL" = c("row_names")
        ),
        new.table = TRUE
    )
}


##                                                                           ##
###############################################################################


#####################################################
# (15) Function to list all tables in a database     #
#####################################################
#' @title list.db.tables.in.db
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
list.db.tables.in.db <- function(dbname = "reference_categories_db_new",
                                 user = "boeings",
                                 password = "",
                                 host = "www.biologic-db.org",
                                 port = 6008) {
    library(RMySQL)
    dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
    table.vector <- sort(as.vector(dbGetQuery(dbDB, "SHOW TABLES")[, 1]))
    dbDisconnect(dbDB)
    return(table.vector)
}

# End of function

#####################################################
# (16) Function to list all columns in a db table    #
#####################################################
#' @title list.db.table.col.names
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
list.db.table.col.names <- function(dbtable = "interpro_categori",
                                    dbname = "reference_categories_db_new",
                                    user = "boeings",
                                    password = "",
                                    host = "www.biologic-db.org",
                                    port = 6008) {
    library(RMySQL)
    dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
    column.vector <- sort(as.vector(dbGetQuery(dbDB, paste0("SHOW COLUMNS in ", dbtable))[, 1]))
    dbDisconnect(dbDB)
    return(column.vector)
}

## Usage
# wrap a dataframe directory
## excel(cars)

# Or pipe output with dplyr
## cars %>% excel()

##


###############################################################################


# setGeneric(
#     name="seurat2viewer",
#     def=function(
#         obj,
#         assay = "RNA",
#         #slot = "data",
#         geneSel = NULL,
#         params = NULL,
#         projectName = "test"
#     ) {
#
#         if (is.null(params)){
#             params <- scanObjParams(obj)
#         }
#
#
#         dfCoord <- createDfCoord(obj, params = params)
#         names(dfCoord) <- gsub("[.]", "_", names(dfCoord))
#         params$x_axis <- gsub("[.]", "_", params$x_axis)
#         params$y_axis <- gsub("[.]", "_", params$y_axis)
#         params$splitPlotsBy <- gsub("[.]", "_", params$splitPlotsBy)
#         params$colorPlotsBy <- gsub("[.]", "_", params$colorPlotsBy)
#
#         dfExpr <- createDfExpr(obj = testObj, assay = "RNA")
#
#
#         dfIDTable <- dfExpr
#         dfIDTable[["gene_id"]] <- 0
#         dfIDTable <- unique(dfIDTable[,c("gene", "gene_id")])
#         dfIDTable <- dfIDTable[order(dfIDTable$gene, decreasing = F), ]
#         dfIDTable[["gene_id"]] <- 1:nrow(dfIDTable)
#
#
#         ###############################################################################
#         ## Add percentage expressed genes                                            ##
#
#
#         top30Var <- head(
#             x = VariableFeatures(object = testObj),
#             30
#         )
#
#         my_genes <- rownames(x = testObj@assays$RNA)
#         exp <- FetchData(testObj, my_genes)
#         ExprMatrix <- round(as.matrix(colMeans(exp  > 0)) *100,1)
#         colnames(ExprMatrix)[1] <- "count_cut_off"
#         dfExprMatrix <- data.frame(ExprMatrix)
#         dfExprMatrix[["gene"]] <- row.names(dfExprMatrix)
#         dfExprMatrix <- dfExprMatrix[dfExprMatrix$gene %in% top30Var, ]
#         dfExprMatrix <- dfExprMatrix[order(dfExprMatrix$count_cut_off, decreasing = T),]
#         geneDefault = as.vector(dfExprMatrix[1,"gene"])
#
#         ############
#         ## Create database
#         projectDir <- paste0(projectName)
#         dataDir <- paste0(projectDir, "/data")
#         paramDir <- paste0(projectDir, "/parameters")
#
#         connectDir <- paste0(dataDir, "/connect")
#         projectDB <- paste0(projectName, "_DB")
#
#         coordTb <- paste0(projectName, "_meta_data")
#         exprTb <- paste0(projectName, "_gene_expr_tb")
#         geneTb <- paste0(projectName, "_geneID_tb")
#
#         if (!dir.exists(projectDir)){
#             dir.create(projectDir)
#         }
#
#         if (!dir.exists(dataDir)){
#             dir.create(dataDir)
#         }
#
#         if (!dir.exists(connectDir)){
#             dir.create(connectDir)
#         }
#
#         if (!dir.exists(paramDir)){
#             dir.create(paramDir)
#         }
#
#         setwd(dataDir)
#         dfCoord[["row_names"]] <- 1:nrow(dfCoord)
#         conn <- RSQLite::dbConnect(RSQLite::SQLite(), projectDB)
#         RSQLite::dbWriteTable(conn, coordTb, dfCoord, overwrite =T)
#         cmd.string <- paste0("CREATE INDEX idx_cellID ON ",coordTb," (cellID);")
#         res <- DBI::dbGetQuery(
#             conn,
#             cmd.string
#         )
#         cmd.string <- paste0("CREATE INDEX idx_rowNames ON ",coordTb," (row_names);")
#         res <- DBI::dbGetQuery(
#             conn,
#             cmd.string
#         )
#
#         dfExpr[["row_names"]] <- 1:nrow(dfExpr)
#         RSQLite::dbWriteTable(conn, exprTb, dfExpr, overwrite =T)
#         cmd.string <- paste0("CREATE INDEX idx_rows ON ",exprTb," (row_names);")
#         res <- DBI::dbGetQuery(
#             conn,
#             cmd.string
#         )
#         cmd.string <- paste0("CREATE INDEX idx_cells ON ",exprTb," (cellID);")
#         res <- DBI::dbGetQuery(
#             conn,
#             cmd.string
#         )
#
#         RSQLite::dbWriteTable(conn, geneTb, dfIDTable, overwrite =T)
#         RSQLite::dbDisconnect(conn)
#
#
#         dfID <- data.frame(
#             type = "RSQLite",
#             url = "",
#             id = "",
#             id2 = "",
#             db = projectDB,
#             coordTb,
#             exprTb,
#             geneTb,
#             default = geneDefault
#         )
#
#         dfkey <- dfID
#         save(dfkey, file = "dfkey.rda")
#
#         setwd("connect")
#         write.table(
#             dfID,
#             "db.txt",
#             sep = "\t",
#             row.names = F
#         )
#
#
#
#         # setwd("../../parameters")
#         # yamlList <- list(
#         #   "XYsel" = unique(params[["x_axis"]]),
#         #   "XYsel_names" = unique(names(params[["x_axis"]])),
#         #   "allColorOptions" = unique(params[["colorPlotsBy"]]),
#         #   "allColorOptions_names" = unique(names(params[["colorPlotsBy"]])),
#         #   "splitOptions" = unique(params[["splitPlotsBy"]]),
#         #   "splitOptions_names" = unique(names(params[["splitPlotsBy"]])),
#         #   "sampleColorList" = unique(params[["sampleColorList"]]),
#         #   "sampleColorList_names" = unique(names(params[["sampleColorList"]]))
#         # )
#         #
#         # FN <- paste0("parameters.yaml")
#         # yaml::write_yaml(yaml::as.yaml(yamlList), FN, fileEncoding = "UTF-8")
#         # setwd("../")
#         #
#         # if (!dir.exists("Rsc")){
#         #     dir.create("Rsc")
#         # }
#         #
#         # if (!dir.exists("R")){
#         #   dir.create("R")
#         # }
#         #
#         # if (!dir.exists("instSC")){
#         #   dir.create("instSC")
#         # }
#         #
#         # if (!dir.exists("inst")){
#         #   dir.create("inst")
#         # }
#         #
#         # if (!dir.exists("manSC")){
#         #   dir.create("manSC")
#         # }
#         #
#         # if (!dir.exists("man")){
#         #   dir.create("man")
#         # }
#         #
#         # res <- file.copy(system.file("app.r", package = "biologicSC"), ".")
#         # res <- file.copy(system.file("NAMESPACE", package = "biologicSC"), ".")
#         # res <- file.copy(system.file("DESCRIPTION", package = "biologicSC"), ".")
#         #
#         # res <- file.copy(system.file("Rsc", package = "biologicSC"), "Rsc", recursive = T)
#         # files <- list.files("Rsc/Rsc")
#         # res <- file.copy(paste0("Rsc/Rsc/", files), "R")
#         #
#         # res <- file.copy("Rsc", "R", recursive = T)
#         #
#         # res <- file.copy(system.file("instSC", package = "biologicSC"), "instSC", recursive = T)
#         # files <- list.files("instSC/instSC")
#         # res <- file.copy(paste0("instSC/instSC/", files), "inst")
#         #
#         # res <- file.copy(system.file("manSC", package = "biologicSC"), "manSC", recursive = T)
#         # files <- list.files("manSC/manSC")
#         # res <- file.copy(paste0("manSC/manSC/", files), "man")
#
#     }
# )

###############################################################################

###############################################################################
## Create user and assign privileges                                         ##

#' @title assignDbUsersAndPrivileges
#'
#' @description This function allows you to express your love for the superior furry animal.
#' @param agree Do you agree dogs are the best pet? Defaults to TRUE.
#' @keywords database utils
#' @export
#' @import DBI RMySQL
#' @import methods

# Maximum length for maria db username is 16 #

assignDbUsersAndPrivileges <- function(
  accessFilePath = shinyDataPath,
  hostDbUrl = "10.27.241.82",
  port = 6008,
  appUserName = substr(paste0(project_id, "_aUser"), 1, 15),
  geneDefault = NULL,
  domains = c("shiny-bioinformatics.crick.ac.uk", "10.%"),
  dbname = "prim.data.db",
  tables = c("coordTb" = PCAdbTableName, "exprTb" = expDbTable, "geneTb" = geneTb),
  recreateProjectUser = TRUE,
  dbAdminUser = "boeings",
  dbAdminPwd = "db.pwd",
  dataMode = "MySQL"
) {
    ## Maximum length for app user name is 16
    appUserName <- substr(appUserName, 1, 15)

    ############################
    ## Helper function
    doQuery <- function(user = "db.user",
                        password = "db.upload.pwd",
                        host = "host",
                        port = port,
                        dbname = "primDataDB",
                        query = "mysql db query",
                        # existingAccessFileName = existingAccessFileName
                        resOut = FALSE,
                        geneDefault = NULL) {
        library(RMySQL)
        dbDB <- dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = dbname
        )

        tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
            c$message <- stop(paste0("Error in ", query, "."))
        })


        DBI::dbDisconnect(dbDB)
        if (resOut) {
            return(res)
        }
    }


    if (file.exists(paste0(accessFilePath, "db.txt"))) {
        df <- read.delim(paste0(accessFilePath, "db.txt"), header = T, sep = "\t", stringsAsFactors = F)
        sPwd <- as.vector(df$id2)
        sUser <- as.vector(df$id)
    } else {
        sUser <- substr(appUserName, 1, 30)
        sPwd <- c(2:9, letters, LETTERS)
        sPwd <- paste(sample(sPwd, 8), collapse = "")
    }

    if (!file.exists(paste0(accessFilePath, "db.txt"))) {
        ## Create user in db
        for (k in 1:length(domains)) {
            query0 <- paste0("SELECT User, Host FROM mysql.user WHERE User = '", sUser, "' AND Host = '", domains[k], "';")

            res <- doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                port = port,
                dbname = dbname,
                query = query0,
                # existingAccessFileName = existingAccessFileName
                resOut = TRUE
            )

            if (nrow(res) > 0) {
                query0a <- paste0("DROP USER '", sUser, "'@'", domains[k], "';")
                # doQuery(Obio, query = query0a)

                doQuery(
                    user = dbAdminUser,
                    password = dbAdminPwd,
                    host = hostDbUrl,
                    port = port,
                    dbname = dbname,
                    query = query0a,
                    # existingAccessFileName = existingAccessFileName
                    resOut = FALSE
                )
            }

            query1 <- paste0(
                "CREATE USER '",
                sUser,
                "'@'", domains[k], "' IDENTIFIED BY '",
                sPwd,
                "';"
            )

            doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                post = port,
                dbname = dbname,
                query = query1,
                # existingAccessFileName = existingAccessFileName
                resOut = FALSE
            )
        } # End for k-loop user fix


        ## Make password file
        ## Create log-in file ##


        dfID <- data.frame(
            type = "main",
            dataMode = dataMode,
            url = hostDbUrl,
            id = sUser,
            id2 = sPwd,
            db = dbname,
            coordTb = tables["coordTb"],
            exprTb = tables["exprTb"],
            geneTb = tables["geneTb"],
            default = geneDefault,
            port = port
        )

        if (!file.exists(accessFilePath)) {
            dir.create(accessFilePath, recursive = T)
        }

        write.table(dfID, paste0(accessFilePath, "db.txt"), row.names = F, sep = "\t")
        ## Done making password file
    }

    ## Done creating users for all domains                                   ##
    ###########################################################################

    ###########################################################################
    ## GRANT access to the app user to all relevant tables                   ##
    for (i in 1:length(tables)) {
        for (k in 1:length(domains)) {
            query7 <- paste0(
                "GRANT SELECT on ", dbname, ".", tables[i], " TO '", sUser, "'@'", domains[k], "';"
            )

            doQuery(
                user = dbAdminUser,
                password = dbAdminPwd,
                host = hostDbUrl,
                port = port,
                dbname = dbname,
                query = query7,
                # existingAccessFileName = existingAccessFileName
                resOut = FALSE
            )
        }
    }
    ## Done                                                                  ##
    ###########################################################################
}
## End of function assignDbUsersAndPrivileges                                ##
###############################################################################

###############################################################################
## Upload datatable infile                                                   ##

#' @title uploadDbTablInfile
#'
#' @description This function allows you to express your love for the superior furry animal.
#' @param agree Do you agree dogs are the best pet? Defaults to TRUE.
#' @keywords dogs
#' @export
#' @import DBI RMySQL
#' @import methods


uploadDbTableInfile <- function(
  host = NULL,
  port = 6008,
  user = NULL,
  password = NULL,
  prim.data.db = "project.database",
  dbTableName = "rnaseqdbTableName",
  df.data = "df.data.to.upload",
  db.col.parameter.list = list(
      "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
      "VARCHAR(50) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ENSG", "ENSMUSG", "hgnc_symbol", "mgi_symbol", "uniprot", "entrezgene", "display_ptm", "^sequence_window", "p_site_env", "for_GSEA_gene_chip", "associated_gene_name", "gene_type"),
      "VARCHAR(1) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("ppos", "amino_acid", "charge", "known_site"),
      "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
      "INT(8) NULL DEFAULT NULL" = c("row_id", "cluster_order", "cluster_id", "count_cut_off", "^position$", "raw_counts"),
      "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "NES", "logFC", "lg2_avg", "intensity", "^int", "iBAQ", "^localization_prob$"),
      "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue", "^pep$")
  ),
  new.table = TRUE,
  cols2Index = NULL,
  indexName = NULL,
  mode = "MySQL",
  tempFileName = "temp.upload.csv"
) {
    ############################
    ## Helper function
    doQuery <- function(user = "db.user",
                        password = "db.upload.pwd",
                        host = "host",
                        port = port,
                        dbname = "primDataDB",
                        query = "mysql db query",
                        # existingAccessFileName = existingAccessFileName
                        resOut = FALSE) {
        library(RMySQL)
        dbDB <- dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = dbname
        )

        tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
            c$message <- stop(paste0("Error in ", query, "."))
        })


        DBI::dbDisconnect(dbDB)
        if (resOut) {
            return(res)
        }
    }

    ###########################################################################
    ## save table locally for in file upload                                 ##

    write.csv(df.data, tempFileName, row.names = F)
    rm(df.data)

    ##                                                                       ##
    ###########################################################################

    ## Drop existing table if exists

    query1 <- paste0("DROP TABLE IF EXISTS ", dbTableName, ";\n")

    doQuery(
        user = user,
        password = password,
        host = host,
        dbname = prim.data.db,
        query = query1,
        # existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )


    query2 <- paste0(
        # query,
        "CREATE TABLE IF NOT EXISTS ",
        dbTableName,
        " (gene VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci, cellID VARCHAR(100) CHARACTER SET latin1 COLLATE latin1_swedish_ci, lg10Expr DECIMAL(6,3) NULL DEFAULT NULL, row_names INT(10) NOT NULL AUTO_INCREMENT,PRIMARY KEY (row_names)); "
    )

    doQuery(
        user = user,
        password = password,
        host = host,
        dbname = prim.data.db,
        query = query2,
        # existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )

    print("Data is being rendered. This may take a few minutes for larger datasets.")

    ## infile upload
    query3 <- paste0(
        # query,
        "LOAD DATA LOCAL INFILE '",
        tempFileName,
        "' INTO TABLE ",
        dbTableName,
        " FIELDS TERMINATED BY ',' ENCLOSED BY '\"' LINES TERMINATED BY '\n' IGNORE 1 LINES (gene, cellID, lg10Expr, row_names);"
    )


    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query3,
        # existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )

    ## alter and index
    query4 <- paste0(
        # query,
        "ALTER TABLE ", dbTableName, " ADD UNIQUE(row_names);"
    )

    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query4,
        # existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )


    query5 <- paste0(
        # query,
        "CREATE INDEX idx_gene ON ", dbTableName, " (gene);"
    )

    doQuery(
        user = user,
        password = password,
        host = host,
        port = port,
        dbname = prim.data.db,
        query = query5,
        # existingAccessFileName = existingAccessFileName
        resOut = FALSE
    )
    unlink(tempFileName)
    print("Data loaded infile.")
}


## Done                                                                      ##
###############################################################################

###############################################################################
## Function createPowerpointPresentation                                     ##

#' @title doQuery
#' @param user Database username
#' @param password Database password
#' @param host Host URL
#' @param dbname Databasename
#' @param query Query
#' @param resOut resOut
#' @param geneDefault Default gene
#' @param This can be MySQL or SQLite
#' @import RMySQL
#' @import DBI
#' @import RSQLite
#' @return Res
#' @export
doQuery <- function(
  user = "db.user",
  password = "db.upload.pwd",
  host = "host",
  port = 6008,
  dbname = "primDataDB",
  query = "mysql db query",
  # existingAccessFileName = existingAccessFileName
  resOut = FALSE,
  geneDefault = NULL,
  mode = "MySQL"
) {
    # library(RMySQL)
    if (mode == "SQLite") {
        dbDB <- DBI::dbConnect(
            drv = RSQLite::SQLite(),
            dbname = dbname
        )
    } else {
        dbDB <- DBI::dbConnect(
            drv = RMySQL::MySQL(),
            user = user,
            password = password,
            host = host,
            port = port,
            dbname = dbname
        )
    }

    tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
        c$message <- stop(paste0("Error in ", query, "."))
    })


    DBI::dbDisconnect(dbDB)
    if (resOut) {
        return(res)
    }
}
