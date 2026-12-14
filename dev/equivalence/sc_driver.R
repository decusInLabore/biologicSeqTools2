tryCatch({
## Single-cell driver (IPF 578): the biologicSeqTools2 calls of sc_PartC_Analysis.Rmd and the
## dot-plot module, on the IPF bioLOGIC object and a 3000-cell subsample. Writes: test_data only.
SC <- file.path(RUN, "sc"); dir.create(SC, showWarnings = FALSE)
db.pwd <- bst_db_pwd(); host <- "clvd1-db-u-p-31.thecrick.org"
Obio <- readRDS(file.path(WS, "bst_work/fixtures/ipf_obio.rds"))
OsC <- readRDS(file.path(WS, "bst_work/fixtures/ipf_osc_sub3000.rds"))
Obio@parameterList$folder <- paste0(SC, "/")          # keep all writes inside the run folder
Obio@dbDetailList$host <- host; Obio@dbDetailList$primDataDB <- "test_data"; Obio@dbDetailList$db.user <- "babs"
Obio@parameterList$project_id <- "bstoptipf"
Obio <- setMountingPoint(Obio)
Obio <- setAnalysisPaths(Obio)
Obio <- setCrickGenomeAndGeneNameTable(Obio)
Obio <- createAnalysisFolders(Obio)
Obio <- setDataBaseParameters(Obio)
Obio <- biologicSeqTools2::addGeneAnnotation(Obio)
dfAnno <- Obio@dfGeneAnnotation
gid <- Obio@parameterList$geneIDcolumn

## average expression per cluster from the subsample -> main table
Seurat::Idents(OsC) <- if ("clusterName" %in% names(OsC@meta.data)) OsC$clusterName else Seurat::Idents(OsC)
avg <- Seurat::AverageExpression(OsC, assays = "RNA", layer = "data")$RNA
dfNormCounts <- data.frame(gene = rownames(avg), log10(as.matrix(avg) + 1), check.names = FALSE)
names(dfNormCounts) <- gsub("\\.", "_", paste0("norm_counts_Avg_log10_Expr_", names(dfNormCounts)))
names(dfNormCounts) <- gsub("norm_counts_Avg_log10_Expr_gene", "gene", names(dfNormCounts))
dfAnno <- unique(dfAnno[dfAnno[, gid] %in% dfNormCounts$gene, ])
dfAnno <- dfAnno[!duplicated(dfAnno[, gid]), ]
database.table <- merge(dfAnno, dfNormCounts, by.x = gid, by.y = "gene")
Obio@databaseTable <- biologicSeqTools2::datatable.to.website.ptm(
    df.data = database.table, gene.id.column = gid, heatmap.genes = "", n.cluster.genes = 2000,
    count.data = FALSE, logFC.cut.off = 1, selector4heatmap.cols = "norm_counts",
    heatmap.preprocessing = "none", hm.cut.off = 3, n.hm.cluster = 10, count.cut.off.filter = 0)
## MySQL column names are case-insensitive: drop case-duplicates (e.g. Gene_description / gene_description)
Obio@databaseTable <- Obio@databaseTable[, !duplicated(tolower(names(Obio@databaseTable)))]
biologicSeqTools2::upload.datatable.to.database(host = host, user = "babs", password = db.pwd,
    prim.data.db = "test_data", dbTableName = "bstoptipf_gene_table", df.data = Obio@databaseTable,
    db.col.parameter.list = biologicSeqTools2::inferDBcategories(Obio@databaseTable),
    new.table = TRUE, cols2Index = c(gid))
killDbConnections()

## coordinate table (UMAP + meta data)
red <- intersect(c("umap", "tsne", "pca"), Seurat::Reductions(OsC))[1]
dfdbTable <- data.frame(cellID = colnames(OsC), Seurat::Embeddings(OsC, red)[, 1:2], OsC@meta.data[, 1:min(8, ncol(OsC@meta.data))], check.names = FALSE)
names(dfdbTable) <- gsub("\\.", "_", names(dfdbTable))
biologicSeqTools2::upload.datatable.to.database(host = host, user = "babs", password = db.pwd,
    prim.data.db = "test_data", dbTableName = "bstoptipf_PCA", df.data = dfdbTable,
    db.col.parameter.list = biologicSeqTools2::inferDBcategories(dfdbTable), new.table = TRUE)
killDbConnections()

## long expression table, chunked upload (largest single-cell upload path)
mat <- Seurat::GetAssayData(OsC, assay = "RNA", layer = "data")
mat <- mat[Matrix::rowSums(mat > 0) >= 30, ]
tsum <- Matrix::summary(as(mat, "TsparseMatrix"))
dfExpr <- data.frame(gene = rownames(mat)[tsum$i], cellID = colnames(mat)[tsum$j], lg10Expr = round(tsum$x, 3))
biologicSeqTools2::upload.datatable.to.database(host = host, user = "babs", password = db.pwd,
    prim.data.db = "test_data", dbTableName = "bstoptipf_geneID_tb", df.data = dfExpr,
    db.col.parameter.list = biologicSeqTools2::inferDBcategories(dfExpr), new.table = TRUE,
    increment = 50000, cols2Index = "gene")
killDbConnections()

## category reference table
relevant.genes <- unique(Obio@databaseTable[, gid])
assign("relevant.genes", relevant.genes, envir = globalenv())
refs <- list("Hallmark Signatures" = "mysigdb_h_hallmarks", "Pathways" = "mysigdb_c2_1329_canonical_pathways")
for (i in seq_along(refs)) {
    df.ref <- biologicSeqTools2::import.db.table.from.db(dbname = "reference_categories_db_new", dbtable = refs[[i]],
        user = "babs", password = db.pwd, host = host, port = 6008)
    df.temp <- add2labCatSelectionDBtable(df.ref = df.ref, cat_group_name = names(refs)[i],
        reference.gene.vector = relevant.genes, ref.gene.vec.id = "hgnc_symbol", cat_views = NA)
    df.db.table <- if (i == 1) df.temp else rbind(df.temp, df.db.table)
}
upload.datatable.to.database(host = host, user = "babs", password = db.pwd, prim.data.db = "test_data",
    dbTableName = "bstoptipf_cat_reference_db_table", df.data = df.db.table,
    db.col.parameter.list = biologicSeqTools2::inferDBcategories(df.db.table), new.table = TRUE, cols2Index = c("cat_id"))

## settings file + JSON
nm <- names(Obio@databaseTable); sample.order <- nm[grep("norm_counts_", nm)]
sample.colors <- grDevices::rainbow(length(sample.order))
assign("sample.colors", sample.colors, envir = globalenv())
biologicSeqTools2::createSettingsFile(obj = Obio, df.data = Obio@databaseTable, defaultXcolName = sample.order[1],
    defaultYcolName = sample.order[2], primDataTable = "bstoptipf_gene_table", pcaDbTable = "bstoptipf_PCA",
    sample.order = sample.order, heatmapSampleOrder = "", sample.names = "", count.sample.colors = sample.colors,
    ptm.colum = "", count.table.headline = "Avg expr", count.table.sidelabel = "Avg expr",
    venn.slider.selector.strings = sample.order[1:2], plot.selection.strings = sample.order,
    webSiteDir = paste0(SC, "/"), upper_heatmap_limit = 3, lower_heatmap_limit = -3,
    heamap.headline.text = "Heatmap", project_id = "bstoptipf")
setwd(SC)
projectJSON <- biologicSeqTools2::createSettingsJSON(obj = Obio, df.data = Obio@databaseTable,
    defaultXcolName = sample.order[1], defaultYcolName = sample.order[2], primDataTable = "bstoptipf_gene_table",
    pcaDbTable = "bstoptipf_PCA", sample.order = sample.order, heatmapSampleOrder = "", sample.names = "",
    count.sample.colors = sample.colors, ptm.colum = "", count.table.headline = "Avg expr",
    count.table.sidelabel = "Avg expr", venn.slider.selector.strings = sample.order[1:2],
    plot.selection.strings = sample.order, webSiteDir = paste0(SC, "/"), upper_heatmap_limit = 3,
    lower_heatmap_limit = -3, heamap.headline.text = "Heatmap", project_id = "bstoptipf", publicDataset = FALSE)
saveRDS(projectJSON, file.path(SC, "projectJSON.rds"))

## dot plot
dpGenes <- head(rownames(mat)[order(-Matrix::rowSums(mat > 0))], 25)
p <- DotPlotSB(object = OsC, features = dpGenes, group.by = NULL, split.by = NULL, dot.scale = 4, col.min = 0, col.max = 5, assay = "RNA")
saveRDS(ggplot2::layer_data(p), file.path(SC, "dotplot_layer.rds"))
message("[sc] done")

}, error = function(e) message("[sc] FAILED: ", conditionMessage(e)))
