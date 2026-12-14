## Code paths that could only fail before 0.1.0 (see NEWS.md).

test_that("add2labCatSelectionDBtable falls back to reference.gene.vector without a global relevant.genes", {
    skip_if(exists("relevant.genes", envir = globalenv()))
    df.ref <- data.frame(cat_name = c("c1", "c2"), cat_id = c("t__1", "t__2"), cat_item_size = c(3, 2),
                         comments_1 = "", hgnc_symbol = c("A;B;C", "D;E"), mgi_symbol = "", stringsAsFactors = FALSE)
    res <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = "grp",
                                      reference.gene.vector = c("A", "B", "E"), ref.gene.vec.id = "hgnc_symbol")
    expect_equal(res$cat_count[match(c("t__1", "t__2"), res$cat_id)], c(2, 1))
})

test_that("a global relevant.genes still takes precedence (unchanged behaviour)", {
    df.ref <- data.frame(cat_name = "c1", cat_id = "t__1", cat_item_size = 3, comments_1 = "",
                         hgnc_symbol = "A;B;C", mgi_symbol = "", stringsAsFactors = FALSE)
    assign("relevant.genes", c("A"), envir = globalenv()); on.exit(rm("relevant.genes", envir = globalenv()))
    res <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = "grp",
                                      reference.gene.vector = c("A", "B", "C"), ref.gene.vec.id = "hgnc_symbol")
    expect_equal(res$cat_count, 1)
})

test_that("createSRAdownloadScript closes its sink when it fails", {
    skip_if(exists("project.code", envir = globalenv()))
    owd <- setwd(tempdir()); on.exit(setwd(owd))
    n0 <- sink.number()
    expect_error(suppressWarnings(createSRAdownloadScript(sra.id.vector = "SRX1", gse.id.vector = "GSE1")))
    expect_equal(sink.number(), n0)
})

test_that("createRMDscript falls back to obj without a global Obio", {
    skip_if(exists("Obio", envir = globalenv()))
    skip_if_not_installed("knitr")
    owd <- setwd(tempdir()); on.exit(setwd(owd))
    obj <- methods::new("bioLOGIC", scriptVec = c("echo a\n", "echo b\n"))
    expect_error(suppressWarnings(suppressMessages(createRMDscript(obj))), NA)
    expect_true(file.exists("script.txt"))
})

test_that("add2labCatSelectionDBtable counts overlaps like the original row loop", {
    df.ref <- data.frame(cat_name = paste0("c", 1:6), cat_id = paste0("t__", 1:6), cat_item_size = c(3, 2, 0, 4, 1, 2),
                         comments_1 = "", hgnc_symbol = c("A;B;C", "D(1.5);E", "", NA, "a;b", "A;A;B"),
                         mgi_symbol = "", stringsAsFactors = FALSE)
    genes <- c("A", "B", "B", "E", "a", NA, "")
    ## reference: the loop of the original implementation
    ref_count <- vapply(seq_len(nrow(df.ref)), function(i) {
        g <- unlist(strsplit(df.ref[i, "hgnc_symbol"], ";"))
        g <- sapply(g, function(x) unlist(strsplit(x, "\\("))[1])
        g <- as.vector(na.omit(g)); g <- g[g != ""]
        a <- sum(genes %in% g); b <- sum(toupper(genes) %in% g); as.numeric(if (a >= b) a else b)
    }, numeric(1))
    res <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = "grp",
                                      reference.gene.vector = genes, ref.gene.vec.id = "hgnc_symbol")
    expect_identical(res$cat_count, ref_count)
})
