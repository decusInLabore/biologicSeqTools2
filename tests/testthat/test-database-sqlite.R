test_that("upload.datatable.to.database writes all chunks (SQLite)", {
    skip_if_not_installed("RSQLite")
    dbf <- file.path(tempfile("bstdb"), "test.sqlite")
    df <- data.frame(gene = paste0("g", 1:103), norm_counts_A = round(seq(0.5, 51.5, by = 0.5), 3),
                     logFC = round(sin(1:103), 3), stringsAsFactors = FALSE)
    out <- capture.output(upload.datatable.to.database(
        prim.data.db = dbf, dbTableName = "t1", df.data = df,
        db.col.parameter.list = list("VARCHAR(50)" = "gene", "DECIMAL(6,3)" = c("norm_counts", "logFC"),
                                     "BIGINT(8)" = "row_names"),
        increment = 25, new.table = TRUE, mode = "SQLite"))
    con <- DBI::dbConnect(RSQLite::SQLite(), dbf); on.exit(DBI::dbDisconnect(con))
    back <- DBI::dbReadTable(con, "t1")
    expect_equal(nrow(back), 103)
    expect_equal(back$gene, df$gene)
    expect_equal(back$row_names, 1:103)
    expect_equal(back$logFC, df$logFC)
})

test_that("inferDBcategories assigns every column", {
    df <- data.frame(gene = "a", norm_counts_x = 1.5, n = 2L, flag = TRUE, stringsAsFactors = FALSE)
    cats <- inferDBcategories(df)
    expect_type(cats, "list")
    expect_setequal(unname(unlist(lapply(cats, function(p) names(df)[sapply(names(df), function(n) any(sapply(p, grepl, n)))]))) , names(df))
})
