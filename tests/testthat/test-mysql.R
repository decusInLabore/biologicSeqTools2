## Optional: round trip against a MySQL test schema. Set BST_TEST_MYSQL_HOST,
## BST_TEST_MYSQL_PORT, BST_TEST_MYSQL_DB, BST_TEST_MYSQL_USER, BST_TEST_MYSQL_PWD.
test_that("upload.datatable.to.database round trip (MySQL)", {
    host <- Sys.getenv("BST_TEST_MYSQL_HOST")
    skip_if(host == "", "MySQL test variables not set")
    port <- as.integer(Sys.getenv("BST_TEST_MYSQL_PORT", "3306"))
    db <- Sys.getenv("BST_TEST_MYSQL_DB"); user <- Sys.getenv("BST_TEST_MYSQL_USER"); pwd <- Sys.getenv("BST_TEST_MYSQL_PWD")
    tb <- paste0("bsttest_", format(Sys.time(), "%H%M%S"))
    df <- data.frame(gene = paste0("g", 1:57), logFC = round(cos(1:57), 3), stringsAsFactors = FALSE)
    invisible(capture.output(upload.datatable.to.database(host = host, port = port, user = user, password = pwd,
        prim.data.db = db, dbTableName = tb, df.data = df,
        db.col.parameter.list = list("VARCHAR(50)" = "gene", "DECIMAL(6,3)" = "logFC", "BIGINT(8)" = "row_names"),
        increment = 20, new.table = TRUE)))
    back <- import.db.table.from.db(dbtable = tb, dbname = db, user = user, password = pwd, host = host, port = port)
    con <- DBI::dbConnect(RMySQL::MySQL(), user = user, password = pwd, host = host, port = port, dbname = db)
    DBI::dbExecute(con, paste0("DROP TABLE ", tb)); DBI::dbDisconnect(con)
    back <- back[order(back$row_names), ]
    expect_equal(back$gene, df$gene)
    expect_equal(back$logFC, df$logFC)
})
