## Small synthetic bulk RNA-seq project used by the tests and by
## dev/tests/make_reference.R (which stores the outputs of the original code).

make_test_obj <- function() {
    set.seed(42)
    dds0 <- DESeq2::makeExampleDESeqDataSet(n = 400, m = 8, betaSD = 1.5)
    cnt <- DESeq2::counts(dds0)
    ids <- c(paste0("A_", 1:4), paste0("B_", 1:4))
    rownames(cnt) <- sprintf("ENSMUSG%011d", seq_len(nrow(cnt)))
    colnames(cnt) <- ids
    dfDesign <- data.frame(
        sample.id = ids,
        sample.group = rep(c("A", "B"), each = 4),
        dataseries = rep(c("A", "B"), each = 4),
        f_batch = rep(c("x", "y"), 4),
        comp_1 = rep(c("1_A", "2_B"), each = 4),
        comp_2 = rep(c("2_A", "1_B"), each = 4),
        LRT_group = rep(c("A", "B"), each = 4),
        sample.group_color = rep(c("#3264B9", "#B9324B"), each = 4),
        stringsAsFactors = FALSE
    )
    dfModel <- data.frame(
        comparison = c("A_vs_B", "B_vs_A", "LRT_group"),
        comparisonID = c("comp_1", "comp_2", "LRT_group"),
        test = c("Wald", "Wald", "LRT"),
        type = c("DGE", "DGE", "LRT"),
        model = c("~ condition", "~ condition", "~ condition"),
        reducedModel = c("", "", "~1"),
        normalizeAllSamplesTogether = c(FALSE, FALSE, FALSE),
        betaPrior = c("TRUE", "FALSE", ""),
        stringsAsFactors = FALSE
    )
    methods::new(
        "bioLOGIC",
        dfDesign = dfDesign,
        dfModel = dfModel,
        RSEMcountMatrix = cnt,
        dfGeneAnnotation = data.frame(
            ENSMUSG = rownames(cnt),
            mgi_symbol = paste0("Gene", seq_len(nrow(cnt))),
            hgnc_symbol = paste0("GENE", seq_len(nrow(cnt))),
            stringsAsFactors = FALSE
        ),
        parameterList = list(geneIDcolumn = "mgi_symbol",
            batchMode = FALSE, parallelProcessing = FALSE,
            primaryAlignmentGeneID = "ENSMUSG", NtopGenes = 100,
            project_id = "bsttest"
        )
    )
}

## Summary table in the shape that PartB passes to datatable.to.website.ptm()
make_summary_table <- function(obj) {
    nc <- obj@DESeqNormReadCountsTable
    names(nc) <- paste0("norm_counts_", names(nc))
    df <- data.frame(ENSMUSG = rownames(nc), nc, check.names = FALSE, stringsAsFactors = FALSE)
    df$hgnc_symbol <- paste0("GENE", seq_len(nrow(df)))
    df <- merge(df, obj@DEseq2contrastTable, by = "ENSMUSG", all.x = TRUE)
    df[is.na(df)] <- 0
    df$logFC_cut_off <- as.integer(abs(df[[grep("contrast_1_logFC", names(df))[1]]]) > 1)
    df
}

## Run the calls whose outputs are compared with the stored reference.
## Plot objects are excluded (they hold environments that differ between sessions).
run_reference_pipeline <- function() {
    owd <- setwd(tempdir())
    on.exit(setwd(owd))
    obj <- make_test_obj()
    obj <- createDdsObject(obj)
    obj <- addCoVar(obj, avgCountCutOffperSample = 1, selectionColName = "aboveCutOff",
                    dfBaseData = obj@DESeqNormReadCountsTable, rowNameID = "ENSMUSG")
    obj <- doPCA(obj, pcaDimensionsToInvestigate = 1:3, Ntop4pca = 100,
                 avgCountCutOffperSample = 0, pcaSelectionVec = NULL)
    obj <- doLinearFittings(obj, designColSelector = c("sample.group", "f_batch"),
                            mode = "independentVariation", Ntop4pca = 100, plotname = "p")
    obj <- LRTanalysis(obj, createNewResultTable = TRUE)
    obj <- DGEanalysis(obj, createNewResultTable = TRUE)
    dfSum <- make_summary_table(obj)
    ptm <- lapply(c(lg2.row.avg = "lg2.row.avg", lg2 = "lg2", none = "none"), function(pp) {
        datatable.to.website.ptm(df.data = dfSum, gene.id.column = "ENSMUSG", heatmap.genes = "",
            n.cluster.genes = 150, count.data = TRUE, logFC.cut.off = 1,
            selector4heatmap.cols = "norm_counts", heatmap.preprocessing = pp,
            hm.cut.off = 4, n.hm.cluster = 4, count.cut.off.filter = 0)
    })
    list(
        DESeqNormReadCountsTable = obj@DESeqNormReadCountsTable,
        dfRowVar = obj@dataTableList$dfRowVar,
        dfPCA = obj@dfPCA,
        PCApercentVar = obj@PCApercentVar,
        dfPCAgenes = obj@dfPCAgenes,
        Ntop4pcaGeneSelection = obj@dataTableList$Ntop4pcaGeneSelection,
        DEseq2LRTtable = obj@DEseq2LRTtable,
        DEseq2contrastTable = obj@DEseq2contrastTable,
        ptm = ptm,
        inferDBcategories = inferDBcategories(ptm$lg2.row.avg),
        hpc = hpcClusterSubmisison(CMDstring = "ls -l", jobname = "bstjob", cores = 2, memPerCpu = 4000,
                                   logFN = "x.slurm", commands.text.file = "commands.txt"),
        concat = createConcatenateFASTQfilesShellScript(dfConCat = data.frame(
            srxFASTQname = c("SRX1.fastq.gz", "SRX1.fastq.gz", "SRX2.fastq.gz"),
            srrFASTQname = c("SRR1.fastq.gz", "SRR2.fastq.gz", "SRR3.fastq.gz")))
    )
}
