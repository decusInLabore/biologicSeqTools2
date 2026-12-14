## Direct calls for functions not used by the house templates / IPF scripts.
## Every call is wrapped in try(): an error is part of the recorded behaviour.
FIX <- file.path(RUN, "fix"); dir.create(FIX, showWarnings = FALSE); owd <- setwd(FIX)
db.pwd <<- bst_db_pwd(); host <<- "clvd1-db-u-p-31.thecrick.org"; db.user <<- "babs"
FN <- list.files(file.path(RUN, "workdir"), pattern = "bioLOGIC.Robj$", full.names = TRUE); load(FN)
con <- DBI::dbConnect(RMySQL::MySQL(), user = "babs", password = db.pwd, host = host, port = 6008, dbname = "test_data")
for (q in c("CREATE TABLE IF NOT EXISTS bstopt_project_description_table LIKE reference_categories_db_new.project_description_table",
            "CREATE TABLE IF NOT EXISTS bstopt_project_db_table LIKE reference_categories_db_new.project_db_table"))
    tryCatch(DBI::dbExecute(con, q), error = function(e) message("[fix] ", conditionMessage(e)))
DBI::dbDisconnect(con)
T <- function(expr) { setTimeLimit(elapsed = 300, transient = TRUE); on.exit(setTimeLimit(elapsed = Inf)); invisible(try(expr, silent = TRUE)) }  # 5 min cap per call (old code has unbounded loops)

## object methods (bulk Obio after Part B)
T(setGenomeAndGeneNameTable(Obio))
T(createAlignmentShellScript(Obio))
T(createTrimGaloreShellScript(Obio))
T(createRMDscript(Obio))
T(prepareRSEMcountMatrix(Obio))
T(createPCAloadingPlots(Obio))
T(createSampleDendrogram(Obio, Ntop4pca = 500, plotname = "dendrogram"))
T(doDGEanalysis(Obio))
T(doLRTanalysis(Obio))

## script generators
T(createSRAdownloadScript(sra.id.vector = c("SRX100001", "SRX100002"), gse.id.vector = "GSE1", datadir = paste0(FIX, "/"), fastqDir = "./"))
T(createSRRdownloadScript(srr.id.vector = c("SRR1", "SRR2"), sra.id.vector = c("SRX1", "SRX1"), gse.id.vector = "GSE1", datadir = paste0(FIX, "/"), project.code = "bstopt"))
T(createConcatenateFASTQfilesShellScript(dfConCat = data.frame(srxFASTQname = c("SRX1.fastq.gz", "SRX1.fastq.gz", "SRX2.fastq.gz"), srrFASTQname = c("SRR1.fastq.gz", "SRR2.fastq.gz", "SRR3.fastq.gz"))))
T(hpcClusterSubmisison(CMDstring = "ls -l", jobname = "bstjob", cores = 2, memPerCpu = 4000, logFN = "x.slurm", commands.text.file = "commands.txt"))
T(create.rnaseqc.script(df.design = Obio@dfDesign, sample.column = "sample.id", project.code = "bstopt", basedataDir = FIX))
T(create.timecourse.cat.lines(df.design = Obio@dfDesign))

## tables, heatmaps, Excel
dbt <- Obio@databaseTable
lfc <- grep("^contrast_1_logFC", names(dbt), value = TRUE)[1]; padj <- grep("^contrast_1_padj", names(dbt), value = TRUE)[1]
T(selectHeatmapGenes(dfData = dbt, selCol = lfc, cutOff = 1, pSelCol = padj, pCutOff = 0.05, zeroOneCol = "logFC_cut_off", geneID = "hgnc_symbol"))
nc <- grep("^norm_counts_", names(dbt), value = TRUE)
m <- as.matrix(dbt[order(-apply(dbt[, nc], 1, var))[1:200], nc]); m <- m[rowSums(m) > 0, ]; m <- t(scale(t(log2(m + 1))))
T(make.hm(m.df1 = m, filename = file.path(FIX, "heatmap"), k.number = 5))
xl <- list(contrast1 = head(dbt[order(dbt[[padj]]), c("hgnc_symbol", lfc, padj)], 500), design = Obio@dfDesign)
T(createExcelWorkbook(excelList = xl, outPutFN = file.path(FIX, "bst.result.table.xlsx")))
if (file.exists(file.path(FIX, "bst.result.table.xlsx"))) saveRDS(lapply(openxlsx::getSheetNames(file.path(FIX, "bst.result.table.xlsx")), function(s) openxlsx::read.xlsx(file.path(FIX, "bst.result.table.xlsx"), sheet = s)), file.path(FIX, "xlsx_content.rds"))
T(create.website.parameters(df.data = dbt, gene.id.column = "hgnc_symbol", project_id = "bstopt19010", database = "test_data"))

## settings files (writers read the globals sample.colors / primDataDB, as in the templates)
primDataDB <<- "test_data"
sample.order <- gsub("\\.", "_", unique(paste0("norm_counts_", Obio@dfDesign$sample.id)))
sample.order <- sample.order[sample.order %in% names(dbt)]
sample.colors <<- rep("#000000", length(sample.order))
T(createSettingsFile(obj = Obio, df.data = dbt, defaultXcolName = lfc, defaultYcolName = padj,
    primDataTable = Obio@parameterList$rnaseqdbTableName, pcaDbTable = Obio@parameterList$PCAdbTableName,
    sample.order = sample.order, heatmapSampleOrder = "", sample.names = "",
    count.sample.colors = rep("#000000", length(sample.order)), ptm.colum = "",
    count.table.headline = "TPM", count.table.sidelabel = "TPM",
    venn.slider.selector.strings = grep("contrast_", names(dbt), value = TRUE)[1:4],
    plot.selection.strings = grep("_logFC_|_lg10p_", names(dbt), value = TRUE),
    webSiteDir = paste0(FIX, "/"), upper_heatmap_limit = 3, lower_heatmap_limit = -3,
    heamap.headline.text = "Heatmap", project_id = "bstopt19010"))
T(createSeuratSettingsFile(labname = "Pachnis", prim.data.db = "test_data", cat.ref.db.table = "bstopt19010_cat_reference_db_table",
    rnaseqdbTableName = Obio@parameterList$rnaseqdbTableName, geneIDcolumn = "mgi_symbol", df.data = dbt,
    defaultXcolName = lfc, defaultYcolName = padj, sample.order = sample.order))

## legacy DESeq2 wrapper
T(do.differential.expression.analyis(raw.counts.filt = Obio@RSEMcountMatrix, DEseq2Dir = file.path(FIX, "DESeq2"),
    df.design = Obio@dfDesign, gene.id = "ENSMUSG"))

## database helpers (reads: reference DB; writes: test_data only)
T(list.db.table.col.names(dbtable = "mysigdb_h_hallmarks", dbname = "reference_categories_db_new", user = "babs", password = db.pwd, host = host))
T(listExistingProjects(user = "babs", password = db.pwd, host = host, dbname = "reference_categories_db_new", dbtable = "project_description_table"))
T(createNewProject(dbname = "test_data", dbtable = "bstopt_project_description_table", password = db.pwd,
    project_name = "bst test project", project_lab = ";Pachnis;", project_description = "bst equivalence test"))
T(addProject2ProjectTable(dbname = "test_data", dbtable = "bstopt_project_db_table", password = db.pwd,
    experiment_id = "bstopt19010", experiment_question = "q", experiment_description = "d", experiment_owner = ";a;", experiment_lab = ";Pachnis;"))
T(uploadDbTableInfile(host = host, user = "babs", password = db.pwd, prim.data.db = "test_data", dbTableName = "bstopt_infile",
    df.data = head(dbt[, c("hgnc_symbol", lfc, padj)], 2000), db.col.parameter.list = biologicSeqTools2::inferDBcategories(head(dbt[, c("hgnc_symbol", lfc, padj)], 2000))))
T(assignDbUsersAndPrivileges(accessFilePath = paste0(FIX, "/db.txt"), hostDbUrl = host, port = 6008, appUserName = "bstopt_aUser",
    geneDefault = "Actb", domains = c("10.%"), dbname = "test_data",
    tables = c("coordTb" = "bstopt19010_PCA", "exprTb" = "bstopt19010_bulk_rna_seq_table", "geneTb" = "bstopt19010_designTable"),
    recreateProjectUser = TRUE, dbAdminUser = "babs", dbAdminPwd = db.pwd))
T(create.GSEA.table(GSEADir = file.path(FIX, "GSEA_missing"), host = host, db.user = "babs", db.password = db.pwd, df.dataTable = dbt, outputDir = FIX, project.code = "bstopt"))

## excel(): not wrapped (uses deparse(substitute())); call directly, record value
set.seed(7); ex <- try(excel(head(dbt[, 1:3])), silent = TRUE)
saveRDS(list(excel = ex), file.path(FIX, "excel_direct.rds"))
setwd(owd); message("[fix] done")
