.libPaths(c("<WORKSPACE>/bst_work/rlib_main", .libPaths())); suppressPackageStartupMessages(library(biologicSeqTools2))
P <- "/nemo/stp/babs/working/boeings/Projects/yunemvam/brintha.selvarajah/578_scRNAseq_IPF_integration_GSE136831_GSE136831_GSE128033"
e <- new.env(); load(file.path(P, "data/biologic_active_object/IPF.bioLOGIC.Robj"), envir = e); Obio <- e$Obio
Obio@ObjDds <- methods::new("bioLOGIC")@ObjDds   # empty prototype: the saved one needs a newer Bioconductor (Seqinfo)
for (s in methods::slotNames(Obio)) { x <- methods::slot(Obio, s); ok <- tryCatch({ serialize(x, NULL); TRUE }, error = function(e) FALSE); cat(s, class(x)[1], ok, "\n") }
saveRDS(Obio, "<WORKSPACE>/bst_work/fixtures/ipf_obio_tmp.rds"); file.rename("<WORKSPACE>/bst_work/fixtures/ipf_obio_tmp.rds", "<WORKSPACE>/bst_work/fixtures/ipf_obio.rds")
x <- readRDS("<WORKSPACE>/bst_work/fixtures/ipf_obio.rds"); cat("reload ok", class(x), "\n")
