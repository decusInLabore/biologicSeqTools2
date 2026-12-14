## PartC driver: the biologicSeqTools2 calls of the house PartC_Database_Upload.Rmd
## (272B template), redirected to the test_data schema. Template-only steps
## (copying to the web server, MySQL user creation/grants) are not package code
## and are left out. Reference reads stay read-only.
hpc.mount <- "/camp/stp/babs/working/boeings/"
db.pwd <- bst_db_pwd()
TS <- "2026-12-13 00:00:00"                     # fixed timestamp (reproducible DB content)
host <- "clvd1-db-u-p-31.thecrick.org"
FN <- list.files(file.path(RUN, "workdir"), pattern = "bioLOGIC.Robj$", full.names = TRUE)
stopifnot(length(FN) == 1); load(FN)

## structure-only templates that add.category.to.lab.reference.table.hs expects in its schema
con <- DBI::dbConnect(RMySQL::MySQL(), user = "babs", password = db.pwd, host = host, port = 6008, dbname = "test_data")
for (q in c("CREATE TABLE IF NOT EXISTS ag_lab_categories LIKE reference_categories_db_new.ag_lab_categories",
            "CREATE TABLE IF NOT EXISTS js_lab_categories LIKE reference_categories_db_new.js_lab_categories",
            "CREATE TABLE IF NOT EXISTS bstopt_category_description LIKE internal_categories.category_description")) {
    r <- tryCatch(DBI::dbExecute(con, q), error = function(e) message("[partC] ", conditionMessage(e)))
}
DBI::dbDisconnect(con)

## --- PCA table ---------------------------------------------------------------
dfPCA <- Obio@dfPCA
names(dfPCA) <- gsub("\\.", "_", names(dfPCA))
pcaSampleGroups <- unique(sort(dfPCA$sample_group))
dfColor <- unique(Obio@dfDesign[, c("sample.group", "sample.group_color")])
names(dfColor) <- gsub("\\.", "_", names(dfColor))
if (nrow(dfColor) == length(pcaSampleGroups)) dfPCA <- dplyr::full_join(dfPCA, dfColor, by = "sample_group")
names(dfPCA) <- gsub("sample.group_color", "sample_group_colors", names(dfPCA))
biologicSeqTools2::upload.pca.table.to.db(
    df.pca = dfPCA, host = Obio@dbDetailList$host, prim.data.db = Obio@dbDetailList$primDataDB,
    password = db.pwd, db.user = Obio@dbDetailList$db.user, PCAdbTableName = Obio@parameterList$PCAdbTableName
)

## --- design table ------------------------------------------------------------
dfDesign4upload <- Obio@dfDesign
selVec <- c("sampleID", "sample.id", "sample.group", "dataseries",
    names(dfDesign4upload)[grep("^f_|^LRT_|^comp_|_color$", names(dfDesign4upload))])
selVec <- unique(selVec[selVec %in% names(dfDesign4upload)])
dfDesign4upload <- unique(dfDesign4upload[, selVec])
names(dfDesign4upload) <- gsub("\\.", "_", names(dfDesign4upload))
cmd.vec <- biologicSeqTools2::upload.datatable.to.database(
    host = Obio@dbDetailList$host, user = Obio@dbDetailList$db.user, password = db.pwd,
    prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$designdbTableName,
    df.data = dfDesign4upload, db.col.parameter.list = biologicSeqTools2::inferDBcategories(dfDesign4upload),
    new.table = TRUE
)
killDbConnections()

## --- main table (largest upload) ----------------------------------------------
Obio@databaseTable$Gene_description <- NULL
cmd.vec <- biologicSeqTools2::upload.datatable.to.database(
    host = Obio@dbDetailList$host, user = Obio@dbDetailList$db.user, password = db.pwd,
    prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$rnaseqdbTableName,
    df.data = Obio@databaseTable, db.col.parameter.list = biologicSeqTools2::inferDBcategories(Obio@databaseTable),
    new.table = TRUE
)
killDbConnections()

## --- settings JSON -----------------------------------------------------------
sample.order <- gsub("\\.", "_", unique(paste0("norm_counts_", Obio@dfDesign$sample.id)))
orderVec <- names(Obio@databaseTable)
lg2Order <- gsub("norm_counts_", "lg2_avg_", sample.order)
orderVec <- c(orderVec[!(orderVec %in% c(sample.order, lg2Order))], sample.order, lg2Order)
orderVec <- orderVec[orderVec %in% names(Obio@databaseTable)]
Obio@databaseTable <- Obio@databaseTable[, orderVec]
dfColor <- unique(Obio@dfDesign[, c("sample.id", "sample.group_color")])
dfColor$sample.id <- gsub("\\.", "_", dfColor$sample.id)
row.names(dfColor) <- dfColor$sample.id
sample.colors <- as.vector(dfColor[gsub("norm_counts_", "", sample.order), "sample.group_color"])
assign("sample.colors", sample.colors, envir = globalenv())  # settings writers read this global (as in the templates)
nm <- names(Obio@databaseTable)
defaultVennSel <- nm[grep("contrast_|add_venn_|_TsCor_", nm)]
rmVec <- grep("contrast_P_|_lg2BaseMean_|_padj_LRT_|_lg10p_|_stat_|pValueCor_", defaultVennSel)
if (length(rmVec) > 0) defaultVennSel <- defaultVennSel[-rmVec]
defaultVennSel <- c(defaultVennSel, nm[grep("contrast_L_lg10p", nm)])
defaults <- sort(nm[grep("contrast_", nm)])
xdefault <- defaults[grep("contrast_1_logFC", defaults)]; if (length(xdefault) == 0) xdefault <- defaults[1]
ydefault <- defaults[grep("contrast_1_lg10p", defaults)]; if (length(ydefault) == 0) ydefault <- defaults[2]
plotSelection <- nm[grep("_logFC_|contrast_P_PCA_estimatePCA|_lg10p_|lg2BaseMean|corCoef", nm)]
webDir <- file.path(RUN, "web/"); dir.create(webDir, showWarnings = FALSE)
projectJSON <- biologicSeqTools2::createSettingsJSON(
    obj = Obio, publicDataset = FALSE, df.data = Obio@databaseTable,
    defaultXcolName = xdefault, defaultYcolName = ydefault, timepointName = NULL,
    primDataTable = Obio@parameterList$rnaseqdbTableName, pcaDbTable = Obio@parameterList$PCAdbTableName,
    sample.order = sample.order, heatmapSampleOrder = "", sample.names = "",
    count.sample.colors = sample.colors, ptm.colum = "",
    count.table.headline = Obio@parameterList$count.table.headline,
    count.table.sidelabel = Obio@parameterList$count.table.sidelabel,
    venn.slider.selector.strings = defaultVennSel, plot.selection.strings = plotSelection,
    webSiteDir = webDir, upper_heatmap_limit = 3, lower_heatmap_limit = -3,
    heamap.headline.text = Obio@parameterList$heamap.headline.text,
    project_id = Obio@parameterList$project_id, samplesToExcludeFromTSdisplay = NULL
)
saveRDS(projectJSON, file.path(RUN, "web", "projectJSON.rds"))

## --- operational-style tables in test_data (settings / projects / reports) -----
projectJSONstring <- gsub(" ", "", gsub("[\n]", "", toString(projectJSON)))
dfUpload <- data.frame(id = 1L, experiment_code = Obio@projectDetailList$project_id,
    experiment_settings = projectJSONstring, created_at = TS, updated_at = TS)
colSpec <- list("INT(10) NULL DEFAULT NULL" = c("id"), "LONGTEXT NULL DEFAULT NULL" = c("^experiment_settings$"),
    "VARCHAR(255) CHARACTER SET latin1 COLLATE latin1_swedish_ci" = c("^experiment_code$"),
    "TIMESTAMP NULL DEFAULT CURRENT_TIMESTAMP" = c("created_at", "updated_at"))
biologicSeqTools2::upload.datatable.to.database(host = host, user = "babs", password = db.pwd,
    prim.data.db = "test_data", dbTableName = "bstopt_settings", df.data = dfUpload,
    db.col.parameter.list = colSpec, increment = 5000, new.table = TRUE, first.row.name.index = 1,
    startOnlyWithConnectionCount1 = FALSE, cols2Index = NULL, indexName = NULL, mode = "MySQL", addRowNamesColumn = FALSE)
dfUpload$id <- 2L; dfUpload$experiment_code <- "bstopt_second"
biologicSeqTools2::upload.datatable.to.database(host = host, user = "babs", password = db.pwd,
    prim.data.db = "test_data", dbTableName = "bstopt_settings", df.data = dfUpload,
    db.col.parameter.list = colSpec, increment = 5000, new.table = FALSE, first.row.name.index = 1,
    startOnlyWithConnectionCount1 = FALSE, cols2Index = NULL, indexName = NULL, mode = "MySQL", addRowNamesColumn = FALSE)

## --- project gene categories -> lab categories table (test_data) --------------
res <- Obio@DEseq2contrastTable
dbt <- Obio@databaseTable
gsCol <- if (Obio@parameterList$geneIDcolumn %in% c("hgnc_symbol", "mgi_symbol")) Obio@parameterList$geneIDcolumn else "hgnc_symbol"
lfc <- grep("^contrast_1_logFC", names(dbt), value = TRUE)[1]
ord <- order(dbt[[lfc]], decreasing = TRUE)
UploadList <- list(
    "bstopt comp1 up" = list(geneVec = unique(dbt$hgnc_symbol[ord][1:60]), cat_type = "temp_bstopt19010", data_source = "bst test"),
    "bstopt comp1 down" = list(geneVec = unique(rev(dbt$hgnc_symbol[ord])[1:60]), cat_type = "temp_bstopt19010", data_source = "bst test")
)
UploadList <- lapply(UploadList, function(x) { x$geneVec <- x$geneVec[!is.na(x$geneVec) & x$geneVec != ""]; x })
first <- TRUE
for (i in seq_along(UploadList)) {
    catID <- biologicSeqTools2::add.category.to.lab.reference.table.hs(
        host = host, pwd = db.pwd, user = "babs", cat.ref.db = "test_data",
        cat.ref.db.table = Obio@parameterList$lab.categories.table,
        gene.vector = UploadList[[i]]$geneVec, gene.id = "hgnc_symbol",
        mm.hs.conversion.file = paste0(hpc.mount, "Projects/reference_data/20160303.homologene.data.txt"),
        cat_name = names(UploadList)[i], cat_type = UploadList[[i]]$cat_type,
        data_source = UploadList[[i]]$data_source, comments_1 = "", comments_2 = "",
        new.lab.category.table = FALSE, cat.description.db = "test_data",
        cat.description.db.table = "bstopt_category_description",
        cat.description.text = "bst equivalence test category", lab.name = "Pachnis"
    )
    first <- FALSE
    UploadList[[i]]$cat_id <- catID
}
saveRDS(UploadList, file.path(RUN, "web", "UploadList.rds"))

## --- reference category tables -> project cat reference table -----------------
availableTables <- biologicSeqTools2::list.db.tables.in.db(dbname = "reference_categories_db_new",
    password = db.pwd, host = host, user = "babs")
saveRDS(availableTables, file.path(RUN, "web", "availableTables.rds"))
refList <- Obio@referenceTableList
if (length(refList) == 0) refList <- list("Hallmark Signatures" = "mysigdb_h_hallmarks", "Pathways" = "mysigdb_c2_1329_canonical_pathways", "GO-BP" = "mysigdb_c5_BP")
relevant.genes <- as.vector(unique(Obio@databaseTable[Obio@databaseTable$cluster_order, gsCol]))
assign("relevant.genes", relevant.genes, envir = globalenv())  # add2labCatSelectionDBtable reads this global (as in the house templates)
for (i in seq_along(refList)) {
    df.ref <- import.db.table.from.db(host = Obio@dbDetailList$host, dbname = Obio@dbDetailList$ref.cat.db,
        dbtable = refList[[i]], user = Obio@dbDetailList$db.user, password = db.pwd)
    df.temp <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = names(refList)[i],
        reference.gene.vector = relevant.genes, ref.gene.vec.id = gsCol, cat_views = NA)
    df.db.table <- if (i == 1) df.temp else rbind(df.temp, df.db.table)
}
df.db.table <- df.db.table[df.db.table$cat_count >= 5, ]
df.ref <- import.db.table.from.db(dbname = "test_data", dbtable = Obio@parameterList$lab.categories.table,
    password = db.pwd, host = host, user = "babs")
df.ref <- df.ref[grep(paste0("temp_", Obio@parameterList$project_id), df.ref$cat_type), ]
if (nrow(df.ref) > 0) {
    df.temp <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = "This project",
        reference.gene.vector = relevant.genes, ref.gene.vec.id = gsCol, cat_views = NA)
    df.db.table <- rbind(df.temp, df.db.table)
}
biologicSeqTools2::upload.datatable.to.database(host = Obio@dbDetailList$host, user = Obio@dbDetailList$db.user,
    password = db.pwd, prim.data.db = Obio@dbDetailList$primDataDB, dbTableName = Obio@parameterList$cat.ref.db.table,
    df.data = df.db.table,
    db.col.parameter.list = list(
        "VARCHAR(255) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("comments_1", "cat_name"),
        "VARCHAR(50) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("cat_id", "cat_group"),
        "VARCHAR(1) CHARACTER SET utf8 COLLATE utf8_general_ci" = c("ppos", "amino_acid", "charge", "known_site"),
        "BIGINT(8) NULL DEFAULT NULL" = c("row_names"),
        "INT(8) NULL DEFAULT NULL" = c("cat_item_size", "cat_count", "cat_views"),
        "DECIMAL(6,3) NULL DEFAULT NULL" = c("cat_weight"),
        "DECIMAL(6,5) NULL DEFAULT NULL" = c("padj", "pvalue", "^pep$")),
    new.table = TRUE)
save(Obio, file = file.path(RUN, "web", "Obio_after_partC.Robj"))
message("[partC] done")
