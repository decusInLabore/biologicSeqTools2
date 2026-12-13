## End: (7c) Create Excel output tables                                      ##
###############################################################################

###############################################################################
## Kill connections                                                          ##


#' Close all open MySQL connections of the current R session
#'
#' @description
#' Utility for the database upload steps (Part C): lists every connection opened
#' with the RMySQL driver in this R session and disconnects it. It is called by
#' [upload.datatable.to.database()] before every chunk upload so that stale
#' connections do not exhaust the server connection limit.
#'
#' @return Invisible `NULL` (the value of the final `for` loop). Called for its
#'   side effects.
#' @details
#' * Connections are listed with `dbListConnections(MySQL())` and closed one by
#'   one with `dbDisconnect()`.
#' * Only RMySQL connections are affected; RSQLite connections stay open.
#' @section Side effects:
#'   Attaches RMySQL with `library(RMySQL)`. Prints the list of connections.
#'   Closes *all* RMySQL connections of the session, including connections
#'   opened by other code.
#' @examples
#' \dontrun{
#' killDbConnections()
#' }
#' @seealso [upload.datatable.to.database()], [doQuery()]
#' @family database functions
#' @export
killDbConnections <- function() {
    ## Attaches RMySQL; every MySQL connection of this R session is closed below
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


###############################################################################
## Function inferDBcategories                                                ##

#' Infer MySQL column types for a data frame
#'
#' @description
#' Builds a column-type specification for [upload.datatable.to.database()]
#' (argument `db.col.parameter.list`) from the content of a data frame. Used in
#' Part C (database upload) and by single-cell / category upload helpers when the
#' columns of a table are not covered by the default type list.
#'
#' @param dfData data.frame whose columns should be typed. Must have at least one
#'   column; column names are used verbatim in the returned regular expressions.
#' @return A named list. Names are MySQL column definitions (for example
#'   `"DECIMAL(6,3) NULL DEFAULT NULL"`); each element is a character vector of
#'   anchored regular expressions `"^<column name>$"`. The element
#'   `"BIGINT(8) NULL DEFAULT NULL"` always contains `"^row_names$"` (appended
#'   at the end, even if `row_names` is already a column of `dfData`).
#' @details
#' * The width of a column is `max(nchar(as.character(x))) + 2`.
#' * Integer columns: `INT(8)` if the width is at most 8, otherwise `BIGINT(8)`.
#' * Other numeric columns, by column maximum: `<= 1` -> `DECIMAL(6,5)`,
#'   `<= 1000` -> `DECIMAL(6,3)`, `<= 10000` -> `DECIMAL(6,1)`, otherwise
#'   `DECIMAL(9,1)`. Only the maximum is used; minima are ignored.
#' * All non-numeric columns (character, factor, logical): `VARCHAR(100)` (utf8)
#'   if the width is below 100, otherwise `VARCHAR(255)`. The `VARCHAR(50)` and
#'   `VARCHAR(10)` branches are never reached.
#' @section Side effects:
#'   None. Columns that are entirely `NA` produce warnings from `max()`.
#' @note Because only the column maximum is inspected, columns with large
#'   negative values (e.g. a logFC column with maximum below 1) can receive a
#'   type that cannot hold them, and strings longer than 253 characters are typed
#'   `VARCHAR(255)`.
#' @examples
#' \dontrun{
#' dbCatList <- inferDBcategories(dfData = dfUpload)
#' upload.datatable.to.database(
#'     host = host, user = db.user, password = db.pwd,
#'     prim.data.db = "project_data_db", dbTableName = "p123_sc_table",
#'     df.data = dfUpload, db.col.parameter.list = dbCatList,
#'     new.table = TRUE
#' )
#' }
#' @seealso [upload.datatable.to.database()]
#' @family database functions
#' @export
inferDBcategories <- function(
  dfData
) {
    dbCatList <- list()

    for (i in 1:ncol(dfData)) {
        classLabel <- ""
        ## Width of the longest value as text, plus 2 characters of headroom
        maxStringLength <- max(nchar(as.character(dfData[, i])), na.rm = T) + 2

        if (is.numeric(dfData[, i])) {
            if (is.integer(dfData[, i])) {
                if (maxStringLength <= 8) {
                    classLabel <- "INT(8) NULL DEFAULT NULL"
                } else {
                    classLabel <- "BIGINT(8) NULL DEFAULT NULL"
                }
            } else {
                ## Precision is chosen from the column maximum only; negative values are not considered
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
            ## The < 50 and < 10 branches below are unreachable because < 100 is tested first
            if (maxStringLength < 100) {
                classLabel <- "VARCHAR(100) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 50) {
                classLabel <- "VARCHAR(50) CHARACTER SET utf8 COLLATE utf8_general_ci"
            } else if (maxStringLength < 10) {
                classLabel <- "VARCHAR(10) CHARACTER SET utf8 COLLATE utf8_general_ci"
            }
        }

        ## Collect anchored regex patterns ^col$ per MySQL column type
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
#' Upload a PCA coordinate table to a MySQL database
#'
#' @description
#' Legacy Part C helper that writes a table of PCA coordinates (one row per
#' sample) to a MySQL database for the project web viewer, adds sample-group
#' colours if missing, and sets column types.
#'
#' @param df.pca data.frame with one row per sample. Must contain a `sample_id`
#'   column, at least one column whose name contains `sample_group` (unless a
#'   `sample_group_color` column is already present) and coordinate columns named
#'   `PC1`, `PC2`, ... (or `pca1`, `pca2`, ..., which are renamed).
#' @param host Character. MySQL server host. Default `"www.biologic-db.org"` is a
#'   legacy hard-coded server and normally has to be replaced.
#' @param port Numeric. MySQL server port. Default `6008`.
#' @param prim.data.db Character. Name of the target database; created if it
#'   does not exist. Default `"vtl_data"` is an example and must be replaced.
#' @param password Character. Password used for the first and third connection.
#'   The table itself is written over a connection that uses the global variable
#'   `db.pwd` instead (see Note). Default `""`.
#' @param db.user Character. MySQL user name. Default `"boeings"`.
#' @param PCAdbTableName Character. Name of the table to create. Default
#'   `"P79_VTL_ES_PCA"` is an example value that must be replaced.
#' @return Invisible `NULL` (the value of the final `for` loop). Called for its
#'   side effects.
#' @details
#' * If no column name contains `sample_group_color`, a colour column
#'   `sample_group_colors...` is created for every `sample_group...` column using
#'   `scales::hue_pal()` and merged in by group (row order can change).
#' * Column names starting with `pca` are renamed to `PC...`.
#' * A `row_names` column `1:nrow(df.pca)` is added.
#' * `CREATE DATABASE IF NOT EXISTS`, `DROP TABLE IF EXISTS`, `dbWriteTable()`.
#' * `row_names` is made UNIQUE and PRIMARY KEY; `sample_id` and all
#'   `sample_group*` columns become `VARCHAR(100)` (latin1); all `PC*` columns
#'   become `DECIMAL(6,3)`.
#' @section Side effects:
#'   Attaches scales and RMySQL with `library()`. Reads the global variable
#'   `db.pwd`. Creates the database if needed and drops/recreates table
#'   `PCAdbTableName`. Opens three MySQL connections that are not closed.
#' @note Requires the global variable `db.pwd`. Fails if `df.pca` has neither a
#'   `sample_group` nor a `sample_group_color` column, if it has no `PC`/`pca`
#'   columns, or if it has no `sample_id` column.
#' @examples
#' \dontrun{
#' upload.pca.table.to.db(
#'     df.pca = dfPCA,
#'     host = host,
#'     port = 6008,
#'     prim.data.db = "project_data_db",
#'     password = db.pwd,
#'     db.user = db.user,
#'     PCAdbTableName = "p123_PCA"
#' )
#' }
#' @seealso [upload.datatable.to.database()], [inferDBcategories()]
#' @family database functions
#' @export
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
    ## Add one hue_pal() colour column per sample_group column unless colours exist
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
        ## Result is not assigned: ^PCA column names stay unchanged (^PC below still matches them)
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
    ## Reconnect to the project database; uses the global db.pwd, not 'password'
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

    ## All PC* columns are stored as DECIMAL(6,3); fails if there is none (1:0)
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
# 2021-08-1 Added sqlite options #
#' Upload a data frame to a MySQL or SQLite database table in chunks
#'
#' @description
#' Central Part C upload function. Writes `df.data` in chunks of `increment`
#' rows to table `dbTableName` of a MySQL database (or SQLite file), then sets
#' column types from `db.col.parameter.list` and optionally adds indices. Used
#' by the house templates for the main RNA-seq result table, category tables and
#' single-cell tables, and by [createNewProject()] and
#' [addProject2ProjectTable()].
#'
#' @param host Character. MySQL server host; ignored (may be `NULL`) if
#'   `mode = "SQLite"`. Default `NULL`.
#' @param port Numeric. MySQL server port. Default `6008`.
#' @param user Character. MySQL user; needs CREATE, DROP, INSERT, ALTER, INDEX
#'   and SELECT privileges. Default `NULL`.
#' @param password Character. MySQL password. Default `NULL`.
#' @param prim.data.db Character. MySQL: database name (created if it does not
#'   exist). SQLite: path to the database file; the parent directory is created
#'   if necessary. Default `"project.database"` is a placeholder.
#' @param dbTableName Character. Name of the target table. Default
#'   `"rnaseqdbTableName"` is a placeholder that must be replaced.
#' @param df.data data.frame to upload. The default `"df.data.to.upload"` is a
#'   placeholder string that must be replaced by a data.frame. Column names
#'   longer than 64 characters are clipped.
#' @param db.col.parameter.list Named list. Names are MySQL column definitions,
#'   elements are character vectors of regular expressions matched (with
#'   `grep()`) against the column names of `df.data`. Every column (including
#'   `row_names`) must be matched by at least one pattern, otherwise the function
#'   stops before uploading. The default covers the standard RNA-seq / proteomics
#'   result columns; [inferDBcategories()] builds a list for arbitrary tables.
#' @param increment Integer. Number of rows uploaded per chunk. Default `5000`.
#' @param new.table Logical. If `TRUE`, the table is dropped first, and after the
#'   upload `row_names` is made UNIQUE and PRIMARY KEY and column types are set
#'   from `db.col.parameter.list`. If `FALSE` (default), rows are appended to an
#'   existing table and no column types are changed.
#' @param first.row.name.index Integer. First value of the generated `row_names`
#'   column. Default `1`; set it higher when appending.
#' @param startOnlyWithConnectionCount1 Logical. If `TRUE`, wait (polling every
#'   30 seconds) until the server reports at most two open connections for the
#'   hard-coded user `boeingS` before starting. MySQL only. Default `FALSE`.
#' @param cols2Index Character vector of column names to index after the upload,
#'   or `NULL` (default) for no indices.
#' @param indexName Character vector of index names, parallel to `cols2Index`;
#'   `NULL` or `NA` entries default to `"idx_<column>"`. Default `NULL`.
#' @param mode Character. `"MySQL"` (default) or `"SQLite"`.
#' @param addRowNamesColumn Logical. If `TRUE` (default), a column `row_names`
#'   with values `first.row.name.index` to
#'   `first.row.name.index + nrow(df.data) - 1` is added (overwriting an existing
#'   one).
#' @return Character vector `mysql.cmd`, returned visibly. With
#'   `new.table = FALSE` it is `""`. With `new.table = TRUE` it is the
#'   `ALTER TABLE ... ADD UNIQUE(row_names)` statement followed by one
#'   `ALTER TABLE ... CHANGE ...` statement per element of
#'   `db.col.parameter.list` (if an element matched no column, the previous
#'   statement is repeated).
#' @details
#' * Optionally waits for a low connection count (see
#'   `startOnlyWithConnectionCount1`).
#' * Creates the MySQL database (`CREATE DATABASE IF NOT EXISTS`) or the SQLite
#'   directory.
#' * Adds `row_names`, then checks that every column is matched by
#'   `db.col.parameter.list`; stops with the unmatched names otherwise.
#' * If `new.table = TRUE`: `DROP TABLE IF EXISTS dbTableName`.
#' * Uploads `ceiling(nrow / increment)` chunks with
#'   `dbWriteTable(append = TRUE)`. Each chunk is retried until it succeeds;
#'   [killDbConnections()] is called before every attempt.
#' * If `new.table = TRUE`: adds UNIQUE and PRIMARY KEY on `row_names` and sets
#'   the column type of every matched column with one `ALTER TABLE` per type.
#'   Errors in these ALTER statements are ignored silently.
#' * For each entry of `cols2Index`: `CREATE INDEX`; on SQLite, random digits are
#'   appended to the index name until it is unique in the database.
#' @section Side effects:
#'   Creates a MySQL database or SQLite directory/file; drops and recreates
#'   `dbTableName` if `new.table = TRUE`; appends rows; alters column types;
#'   creates indices. Calls [killDbConnections()], which closes all RMySQL
#'   connections of the R session. Prints progress messages. Can sleep in
#'   30-second steps (`startOnlyWithConnectionCount1`) and retries failed chunk
#'   uploads indefinitely.
#' @note A failing chunk (e.g. a permanent SQL error) is retried forever. If the
#'   first element of `db.col.parameter.list` matches no column and
#'   `new.table = TRUE`, the function stops after the upload with
#'   "object 'alteration.string' not found". In SQLite mode the column-type
#'   statements use MySQL syntax and are skipped silently, and a `prim.data.db`
#'   path without a directory component (e.g. `"x.db"`) creates a directory of
#'   that name, so the connection fails.
#' @examples
#' \dontrun{
#' upload.datatable.to.database(
#'     host = host,
#'     user = db.user,
#'     password = db.pwd,
#'     prim.data.db = Obio@@parameterList$prim.data.db,
#'     dbTableName = Obio@@parameterList$rnaseqdbTableName,
#'     df.data = Obio@@databaseTable,
#'     db.col.parameter.list = list(
#'         "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("gene_description"),
#'         "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
#'         "DECIMAL(6,3) NULL DEFAULT NULL" = c("norm_counts", "logFC")
#'     ),
#'     new.table = TRUE,
#'     cols2Index = c("hgnc_symbol")
#' )
#' }
#' @seealso [inferDBcategories()], [killDbConnections()],
#'   [uploadDbTableInfile()], [import.db.table.from.db()]
#' @family database functions
#' @import RMySQL RSQLite DBI
#' @export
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
    ## MySQL limits column names to 64 characters
    if (sum(nchar(names(df.data)) > 64) > 0) {
        print("Table names clipped to 64 characters.")
        names(df.data) <- substr(names(df.data), 1, 64)
    }


    ## Optionally wait until the (hard-coded) user has <= 2 open server connections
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
        ## SQLite: create the parent directory of the database file if needed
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

    ## The remaining rows are tracked as an index vector. The chunks are the same
    ## as when the remaining rows were copied into a new data frame after every
    ## chunk, without copying the whole table iter times.
    rowIdx <- seq_len(nrow(df.data))
    for (i in 1:iter) {
        if (length(rowIdx) > increment) {
            limit <- increment
        } else {
            limit <- length(rowIdx)
        }
        ## Take the next chunk
        df.temp <- df.data[rowIdx[1:limit], ]
        rowIdx <- rowIdx[(increment + 1):length(rowIdx)]

        uploaded <- FALSE
        nTry <- 0
        ## Retry this chunk on error (with back-off); stop after 10 failed attempts
        ## instead of retrying a persistent error forever
        while (!uploaded) {
            nTry <- nTry + 1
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
                    if (nTry >= 10) {
                        stop("Upload of ", dbTableName, " failed after 10 attempts: ", conditionMessage(e), call. = FALSE)
                    }
                    Sys.sleep(min(2^(nTry - 1), 30))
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
            ## The message is returned, not printed: failed ALTER statements are silent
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
        ## 'dbname' is never evaluated inside alterDBtable (lazy evaluation), so the undefined variable is harmless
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
        ## initialised so that a first column class without matching columns does not fail
        alteration.string <- NULL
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
            ## alteration.string is undefined here if the first type class matched no column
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


            ## SQLite index names are unique per database: append random digits until unused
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
#' Download a complete table from a MySQL database
#'
#' @description
#' Reads all distinct rows of a MySQL table into a data.frame. Used in Part C and
#' by the project-table helpers ([createNewProject()],
#' [addProject2ProjectTable()]) and category workflows to fetch reference tables.
#'
#' @param dbtable Character. Table name. Default `"interpro_categori"`.
#' @param dbname Character. Database name. Default
#'   `"reference_categories_db_new"`.
#' @param user Character. MySQL user. Default `"boeings"`.
#' @param password Character. MySQL password. Default `""`.
#' @param host Character. MySQL host. Default `"www.biologic-db.org"` is a legacy
#'   hard-coded server.
#' @param port Numeric. MySQL port. Default `6008`.
#' @return data.frame with the result of `SELECT DISTINCT * FROM dbtable` (all
#'   columns of the table, including `row_names` if present).
#' @details
#' * Counts the rows with `SELECT COUNT(*)`.
#' * Downloads `SELECT DISTINCT *` repeatedly until the number of downloaded rows
#'   equals the count, printing a message after each failed attempt.
#' @section Side effects:
#'   Attaches RMySQL with `library(RMySQL)`. Sets `options(warn = -1)` during the
#'   download and restores it on success (not on error). Prints progress.
#' @note The download is repeated without limit while the row count of
#'   `SELECT DISTINCT *` differs from `COUNT(*)`, so a table that contains
#'   duplicate rows makes the function loop forever. The `tryCatch()` error
#'   handler takes no argument, so a database error surfaces as an
#'   "unused argument" error.
#' @examples
#' \dontrun{
#' dfProjects <- import.db.table.from.db(
#'     dbtable = "project_description_table",
#'     dbname = "reference_categories_db_new",
#'     user = db.user,
#'     password = db.pwd,
#'     host = host
#' )
#' }
#' @seealso [list.db.tables.in.db()], [list.db.table.col.names()],
#'   [doQuery()]
#' @family database functions
#' @export
import.db.table.from.db <- function(dbtable = "interpro_categori",
                                    dbname = "reference_categories_db_new",
                                    user = "boeings",
                                    password = "",
                                    host = "www.biologic-db.org",
                                    port = 6008) {
    ## Helper function ##
    ## Silence warnings during download; restored at the end (not on error)
    oldw <- getOption("warn")
    options(warn = -1)
    on.exit(options(warn = oldw), add = TRUE)


    ## End helper function ##


    library(RMySQL)
    ## Create connection
    dbDB <- dbConnect(MySQL(), user = user, password = password, host = host, port = port, dbname = dbname)
    ## Get number of expected rows from query ##
    nrows.to.download <- dbGetQuery(dbDB, paste0("SELECT COUNT(*) FROM ", dbtable))


    dbDisconnect(dbDB)
    download <- TRUE
    i <- 1
    ## Re-download until the DISTINCT row count equals COUNT(*); loops forever if it never does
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
            ## A table with duplicate rows can never match COUNT(*) with SELECT DISTINCT:
            ## stop after 10 attempts instead of downloading forever.
            if (i > 10) {
                stop("Download of ", dbtable, " incomplete after 10 attempts (", nrow(df.data),
                     " distinct rows, ", nrows.to.download, " expected); the table may contain duplicate rows.", call. = FALSE)
            }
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
#' List project names in the project description table
#'
#' @description
#' Returns the distinct project names stored in the project description table of
#' the reference database. Used before [createNewProject()] to check whether a
#' project already exists.
#'
#' @param user Character. MySQL user. Default `"boeings"`.
#' @param password Character. MySQL password. Default `""`.
#' @param host Character. MySQL host. Default `"www.biologic-db.org"` is a legacy
#'   hard-coded server.
#' @param port Numeric. MySQL port. Default `6008`.
#' @param dbname Character. Database name. Default
#'   `"reference_categories_db_new"`.
#' @param dbtable Character. Table with a `project_name` column. Default
#'   `"project_description_table"`.
#' @return Character vector of distinct `project_name` values, sorted.
#' @details
#' * Runs `SELECT DISTINCT project_name FROM dbtable` and sorts the result.
#' @section Side effects:
#'   Attaches RMySQL with `library(RMySQL)`. Opens and closes one connection.
#' @examples
#' \dontrun{
#' listExistingProjects(user = db.user, password = db.pwd, host = host)
#' }
#' @seealso [createNewProject()], [addProject2ProjectTable()]
#' @family database functions
#' @export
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
#' Add a project to the project description table
#'
#' @description
#' Part C helper for the project web viewer: downloads the project description
#' table, writes a backup copy, appends a row for a new project and re-uploads
#' the whole table.
#'
#' @param dbname Character. Database name. Default
#'   `"reference_categories_db_new"`.
#' @param dbtable Character. Table name. Default `"project_description_table"`.
#' @param password Character. Password used to download the table. The default
#'   is the global variable `db.pwd` (evaluated when needed); the upload always
#'   uses the global `db.pwd`.
#' @param project_name Character. Name of the new project. Default
#'   `"G2 Cell Cycle Checkpoint"` is an example value.
#' @param project_lab Character. Semicolon-delimited lab list, e.g.
#'   `";Parker;"` (default, example value).
#' @param project_description Character. Free-text description. The default is
#'   an example value.
#' @return The character vector returned by [upload.datatable.to.database()]
#'   (the ALTER statements used to type the columns).
#' @details
#' * Downloads `dbname.dbtable` with [import.db.table.from.db()] (using its
#'   default user and host), removes `row_names` and duplicate rows.
#' * Writes a backup to
#'   `<hpc.mount>Projects/tybulewiczv/edina.schweighoffer/102_VTL_DEV_build_projectView/basedata/<project.code>backupForProjectDescriptionTable.txt`.
#' * Builds a new row from the function arguments whose names equal the table
#'   columns (normally `project_name`, `project_lab`, `project_description`) and
#'   appends it.
#' * Re-uploads the table with `new.table = TRUE` (drop and recreate).
#' @section Side effects:
#'   Reads the global variables `db.pwd`, `hpc.mount`, `project.code`, `host`
#'   and `db.user`. Writes the backup file described above. Drops and recreates
#'   `dbname.dbtable`. Prints progress (via the upload function).
#' @note Requires the global variables `db.pwd`, `hpc.mount`, `project.code`,
#'   `host` and `db.user`. The backup path is hard-coded to one lab project.
#' @examples
#' \dontrun{
#' listExistingProjects(user = db.user, password = db.pwd, host = host)
#' createNewProject(
#'     password = db.pwd,
#'     project_name = "G2 Cell Cycle Checkpoint",
#'     project_lab = ";Parker;",
#'     project_description = "Effect of PKC variants on the G2 checkpoint."
#' )
#' }
#' @seealso [listExistingProjects()], [addProject2ProjectTable()],
#'   [upload.datatable.to.database()]
#' @family database functions
#' @export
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
    ## Backup path uses the global variables hpc.mount and project.code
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
    ## New row from the arguments whose names equal the table columns (get() finds the formals of this function)
    NewRow <- data.frame(t(unlist(sapply(cols, function(x) get(x)))))

    if (sum(!(names(NewRow) %in% names(dfProjectTable))) == 0) {
        dfProjectTable <- rbind(
            dfProjectTable,
            NewRow
        )
    }

    ## Re-upload the whole table (drop and recreate); uses the globals host, db.user and db.pwd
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
#' Add an experiment to the project (experiment) table
#'
#' @description
#' Part C helper for the project web viewer: downloads the experiment table,
#' writes a backup copy, appends a row describing the current experiment and
#' re-uploads the whole table.
#'
#' @param dbname Character. Database the table is uploaded to. Default
#'   `"reference_categories_db_new"`. The download always uses
#'   `reference_categories_db_new`.
#' @param dbtable Character. Table the result is uploaded to. Default
#'   `"project_db_table"`. The download always uses `project_db_table`.
#' @param password Character. Password used to download the table. Default is
#'   the global variable `db.pwd`; the upload always uses the global `db.pwd`.
#' @param experiment_id Character. Experiment identifier; default is the global
#'   variable `project_id`.
#' @param experiment_question Character. Biological question (example default).
#' @param experiment_description Character. HTML description (example default).
#' @param experiment_owner Character. Semicolon-delimited owner names (example
#'   default).
#' @param experiment_lab Character. Default `";<labname>;"` built from the global
#'   variable `labname`.
#' @param experiment_viewers Character. Semicolon-delimited user ids that may
#'   view the experiment; default built from the global variable `user_ids`.
#' @param experiment_project Character. Semicolon-delimited project name(s), as
#'   created with [createNewProject()] (example default).
#' @param experiment_type Character. Default is the global variable
#'   `experiment.type`.
#' @param experiment_details Character. Free text. Default
#'   `"Experimental details will follow here"`.
#' @param experiment_x_coordinate Character. Default `";Screen;"`.
#' @param experiment_x_coordinate_unit Character. Default `"condition"`.
#' @param experiment_link Character. HTML button linking to
#'   `../<project_id>/report.php`; the default uses the global `project_id`.
#' @param experiment_title Character. Default `""`.
#' @return The character vector returned by [upload.datatable.to.database()]
#'   (the ALTER statements used to type the columns).
#' @details
#' * Downloads `reference_categories_db_new.project_db_table` with
#'   [import.db.table.from.db()] (default user and host), drops rows with an
#'   empty `experiment_id` and the `row_names` column.
#' * Writes a backup to
#'   `<hpc.mount>Projects/tybulewiczv/edina.schweighoffer/102_VTL_DEV_build_projectView/basedata/<project.code>backupForProjectTable.txt`.
#' * Builds a new row from the function arguments whose names equal the table
#'   columns and appends it.
#' * Re-uploads to `dbname.dbtable` with `new.table = TRUE`.
#' @section Side effects:
#'   Reads the global variables `db.pwd`, `project_id`, `labname`, `user_ids`,
#'   `experiment.type` (through defaults), `hpc.mount`, `project.code`, `host`
#'   and `db.user`. Writes the backup file. Drops and recreates
#'   `dbname.dbtable`.
#' @note Requires several global variables (see Side effects). `dbname` and
#'   `dbtable` only affect the upload, not the download.
#' @examples
#' \dontrun{
#' addProject2ProjectTable(
#'     password = db.pwd,
#'     experiment_id = project_id,
#'     experiment_project = ";G2 Cell Cycle Checkpoint;",
#'     experiment_type = "RNA-Seq"
#' )
#' }
#' @seealso [createNewProject()], [listExistingProjects()],
#'   [upload.datatable.to.database()]
#' @family database functions
#' @export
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
    ## dbname/dbtable arguments are not used for the download; source table is hard-coded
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
    ## New row from the arguments whose names equal the table columns
    NewRow <- data.frame(t(unlist(sapply(cols, function(x) get(x)))))

    if (sum(!(names(NewRow) %in% names(dfProjectTable))) == 0) {
        dfProjectTable <- rbind(
            dfProjectTable,
            NewRow
        )
    }

    ## Re-upload to dbname.dbtable (drop and recreate); uses the globals host, db.user and db.pwd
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
#' List all tables of a MySQL database
#'
#' @description
#' Returns the names of all tables in a MySQL database; used in Part C to check
#' which tables already exist before uploading.
#'
#' @param dbname Character. Database name. Default
#'   `"reference_categories_db_new"`.
#' @param user Character. MySQL user. Default `"boeings"`.
#' @param password Character. MySQL password. Default `""`.
#' @param host Character. MySQL host. Default `"www.biologic-db.org"` is a legacy
#'   hard-coded server.
#' @param port Numeric. MySQL port. Default `6008`.
#' @return Character vector of table names, sorted.
#' @details
#' * Runs `SHOW TABLES` and sorts the first column of the result.
#' @section Side effects:
#'   Attaches RMySQL with `library(RMySQL)`. Opens and closes one connection.
#' @examples
#' \dontrun{
#' list.db.tables.in.db(dbname = "project_data_db", user = db.user,
#'     password = db.pwd, host = host)
#' }
#' @seealso [list.db.table.col.names()], [import.db.table.from.db()]
#' @family database functions
#' @export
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
#' List the column names of a MySQL table
#'
#' @description
#' Returns the column names of a MySQL table; used in Part C and category
#' workflows to inspect reference tables.
#'
#' @param dbtable Character. Table name. Default `"interpro_categori"`.
#' @param dbname Character. Database name. Default
#'   `"reference_categories_db_new"`.
#' @param user Character. MySQL user. Default `"boeings"`.
#' @param password Character. MySQL password. Default `""`.
#' @param host Character. MySQL host. Default `"www.biologic-db.org"` is a legacy
#'   hard-coded server.
#' @param port Numeric. MySQL port. Default `6008`.
#' @return Character vector of column names, sorted alphabetically (not in table
#'   order).
#' @details
#' * Runs `SHOW COLUMNS in dbtable` and sorts the `Field` column.
#' @section Side effects:
#'   Attaches RMySQL with `library(RMySQL)`. Opens and closes one connection.
#' @examples
#' \dontrun{
#' list.db.table.col.names(dbtable = "project_db_table", user = db.user,
#'     password = db.pwd, host = host)
#' }
#' @seealso [list.db.tables.in.db()], [import.db.table.from.db()]
#' @family database functions
#' @export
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

# Maximum length for maria db username is 16 #

#' Create a read-only MySQL app user and grant table access
#'
#' @description
#' Single-cell / Shiny app setup step: creates (or reuses) a project-specific
#' MySQL user for the Shiny viewer, writes its credentials to an access file
#' `db.txt`, and grants SELECT on the app tables for every allowed client
#' domain.
#'
#' @param accessFilePath Character. Directory (with trailing slash) where
#'   `db.txt` is read from or written to. Default is the global variable
#'   `shinyDataPath`.
#' @param hostDbUrl Character. MySQL server address. Default `"10.27.241.82"` is
#'   a hard-coded internal IP.
#' @param port Numeric. MySQL port. Default `6008`.
#' @param appUserName Character. Name of the app user; truncated to 15
#'   characters. Default is `"<project_id>_aUser"` built from the global
#'   variable `project_id`.
#' @param geneDefault Character or `NULL`. Default gene for the app, written to
#'   column `default` of `db.txt`; with `NULL` (default) the column is omitted.
#' @param domains Character vector of MySQL host patterns from which the app user
#'   may connect. Default: the Crick Shiny server name and the `10.` subnet
#'   wildcard.
#' @param dbname Character. Database holding the app tables. Default
#'   `"prim.data.db"` is a placeholder string that must be replaced.
#' @param tables Named character vector with elements `coordTb`, `exprTb` and
#'   `geneTb` (table names). Default built from the global variables
#'   `PCAdbTableName`, `expDbTable` and `geneTb`.
#' @param recreateProjectUser Logical. Not used. Default `TRUE`.
#' @param dbAdminUser Character. Admin user that creates users and grants
#'   privileges. Default `"boeings"`.
#' @param dbAdminPwd Character. Admin password. The default `"db.pwd"` is the
#'   literal string, not the global variable, and must be replaced.
#' @param dataMode Character. Written to column `dataMode` of `db.txt`; queries
#'   always use MySQL. Default `"MySQL"`.
#' @return Invisible `NULL` (value of the final `for` loop). Called for its side
#'   effects.
#' @details
#' * If `<accessFilePath>db.txt` exists, the user name (`id`) and password
#'   (`id2`) are read from it and no users are created.
#' * Otherwise a random 8-character password is generated and, for every
#'   domain, an existing user of that name is dropped and the user is created;
#'   then `db.txt` is written with columns `type`, `dataMode`, `url`, `id`,
#'   `id2`, `db`, `coordTb`, `exprTb`, `geneTb`, `default` (if not `NULL`) and
#'   `port`.
#' * For every table and domain: `GRANT SELECT on dbname.table TO user@@domain`.
#' @section Side effects:
#'   Drops and creates MySQL users, grants privileges. Creates `accessFilePath`
#'   and writes `db.txt` containing the app password in plain text. Attaches
#'   RMySQL with `library()` (in the internal helper). Reads the global
#'   variables `shinyDataPath`, `project_id`, `PCAdbTableName`, `expDbTable` and
#'   `geneTb` through defaults.
#' @note When `db.txt` does not exist yet, the `CREATE USER` call passes an
#'   argument `post` that the internal helper does not accept, so the function
#'   stops with an "unused argument" error after the user was dropped. Only the
#'   path with an existing `db.txt` (grants only) completes.
#' @examples
#' \dontrun{
#' assignDbUsersAndPrivileges(
#'     accessFilePath = "/camp/stp/babs/www/shiny/external/users/boeings/p123/data/connect/",
#'     hostDbUrl = host,
#'     appUserName = "p123_aUser",
#'     geneDefault = "GAPDH",
#'     dbname = "project_data_db",
#'     tables = c("coordTb" = "p123_coord", "exprTb" = "p123_expr", "geneTb" = "p123_gene"),
#'     dbAdminUser = db.user,
#'     dbAdminPwd = db.pwd
#' )
#' }
#' @seealso [doQuery()], [uploadDbTableInfile()]
#' @family database functions
#' @export
#' @import DBI RMySQL
#' @import methods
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
    ## Local helper. The default port = port refers to itself, so port must always be passed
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


    ## Reuse credentials from an existing access file, otherwise generate a random 8-character password
    if (file.exists(paste0(accessFilePath, "db.txt"))) {
        df <- read.delim(paste0(accessFilePath, "db.txt"), header = T, sep = "\t", stringsAsFactors = F)
        sPwd <- as.vector(df$id2)
        sUser <- as.vector(df$id)
    } else {
        sUser <- substr(appUserName, 1, 30)
        sPwd <- c(2:9, letters, LETTERS)
        sPwd <- paste(sample(sPwd, 8), collapse = "")
    }

    ## Users are only (re)created when no access file exists yet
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
                port = port,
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
    ## Grant SELECT on every app table to the app user for every domain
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

#' Upload a long-format expression table with LOAD DATA LOCAL INFILE
#'
#' @description
#' Single-cell Part C helper for large expression tables: writes `df.data` to a
#' temporary CSV file and loads it into a new MySQL table with
#' `LOAD DATA LOCAL INFILE`, which is much faster than chunked
#' [upload.datatable.to.database()].
#'
#' @param host Character. MySQL host. Default `NULL`.
#' @param port Numeric. MySQL port. Default `6008`. Not passed to the first two
#'   queries (see Note).
#' @param user Character. MySQL user; needs DROP, CREATE, FILE/INSERT, ALTER and
#'   INDEX privileges. Default `NULL`.
#' @param password Character. MySQL password. Default `NULL`.
#' @param prim.data.db Character. Database name. Default `"project.database"` is
#'   a placeholder.
#' @param dbTableName Character. Table to create. Default `"rnaseqdbTableName"`
#'   is a placeholder.
#' @param df.data data.frame with exactly the four columns `gene`, `cellID`,
#'   `lg10Expr`, `row_names`, in this order (they are loaded by position). The
#'   default `"df.data.to.upload"` is a placeholder string.
#' @param db.col.parameter.list Not used (column types are fixed).
#' @param new.table Not used; the table is always dropped and recreated.
#' @param cols2Index Not used; an index is always created on `gene`.
#' @param indexName Not used.
#' @param mode Not used; MySQL only.
#' @param tempFileName Character. Path of the temporary CSV file, relative to the
#'   working directory. Default `"temp.upload.csv"`.
#' @return Invisibly, the character string `"Data loaded infile."` (value of the
#'   final `print()`).
#' @details
#' * Writes `df.data` to `tempFileName` with `write.csv(row.names = FALSE)`.
#' * `DROP TABLE IF EXISTS`, then `CREATE TABLE` with columns `gene`
#'   VARCHAR(100), `cellID` VARCHAR(100), `lg10Expr` DECIMAL(6,3) and
#'   `row_names` INT AUTO_INCREMENT PRIMARY KEY.
#' * `LOAD DATA LOCAL INFILE` (header line skipped), `ADD UNIQUE(row_names)`,
#'   `CREATE INDEX idx_gene`.
#' * Deletes the temporary file.
#' @section Side effects:
#'   Writes and deletes `tempFileName` in the working directory. Drops and
#'   recreates `dbTableName`. Attaches RMySQL with `library()` (internal
#'   helper). Prints progress.
#' @note The `DROP TABLE` and `CREATE TABLE` calls omit `port`, and the internal
#'   helper's default `port = port` refers to itself, so these calls fail with a
#'   "promise already under evaluation" error; the temporary CSV is then left
#'   behind.
#' @examples
#' \dontrun{
#' uploadDbTableInfile(
#'     host = host,
#'     user = db.user,
#'     password = db.pwd,
#'     prim.data.db = "project_data_db",
#'     dbTableName = "p123_sc_expr",
#'     df.data = dfExpr[, c("gene", "cellID", "lg10Expr", "row_names")],
#'     tempFileName = "temp.upload.csv"
#' )
#' }
#' @seealso [upload.datatable.to.database()], [doQuery()],
#'   [assignDbUsersAndPrivileges()]
#' @family database functions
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
    ## Local helper. The default port = port refers to itself, so port must always be passed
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

    ## CSV for LOAD DATA LOCAL INFILE; columns are loaded by position (gene, cellID, lg10Expr, row_names)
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
        port = port,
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

#' Run a single SQL query on a MySQL or SQLite database
#'
#' @description
#' Opens a connection, runs one statement with `DBI::dbGetQuery()`, closes the
#' connection and optionally returns the result. Used throughout Part C and the
#' single-cell app setup for ad-hoc statements (CREATE, GRANT, SELECT).
#'
#' @param user Character. MySQL user. Default `"db.user"` is a placeholder
#'   string, not the global variable.
#' @param password Character. MySQL password. Default `"db.upload.pwd"` is a
#'   placeholder string.
#' @param host Character. MySQL host. Default `"host"` is a placeholder string.
#' @param port Numeric. MySQL port. Default `6008`.
#' @param dbname Character. Database name (MySQL) or path to the database file
#'   (SQLite). Default `"primDataDB"` is a placeholder.
#' @param query Character. The SQL statement. Default `"mysql db query"` is a
#'   placeholder.
#' @param resOut Logical. If `TRUE`, return the query result. Default `FALSE`.
#' @param geneDefault Not used. Default `NULL`.
#' @param mode Character. `"MySQL"` (default) or `"SQLite"`.
#' @return If `resOut = TRUE`, the data.frame returned by `DBI::dbGetQuery()`;
#'   otherwise invisible `NULL`.
#' @details
#' * Connects with `RSQLite::SQLite()` if `mode = "SQLite"`, otherwise with
#'   `RMySQL::MySQL()`.
#' * Errors are re-thrown as `"Error in <query>."`.
#' @section Side effects:
#'   Executes the statement (which may create, drop or alter objects). Opens one
#'   connection; it is not closed if the query fails.
#' @examples
#' \dontrun{
#' dfRes <- doQuery(
#'     user = db.user,
#'     password = db.pwd,
#'     host = host,
#'     dbname = "project_data_db",
#'     query = "SHOW TABLES;",
#'     resOut = TRUE
#' )
#' }
#' @seealso [upload.datatable.to.database()], [assignDbUsersAndPrivileges()]
#' @family database functions
#' @import RMySQL
#' @import DBI
#' @import RSQLite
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
    ## mode selects the DBI driver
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

    ## Re-throw query errors with the query text; the connection is not closed in that case
    tryCatch(res <- DBI::dbGetQuery(dbDB, query), error = function(c) {
        c$message <- stop(paste0("Error in ", query, "."))
    })


    DBI::dbDisconnect(dbDB)
    if (resOut) {
        return(res)
    }
}
