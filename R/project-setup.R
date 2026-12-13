## Add to script vector                                                      ##
###############################################################################

###############################################################################
## setMountingPoint                                                          ##
#' @title setMountingPoint
#'
#' @description Method to set mounting points. Setting the moutning point according to the local environment.
#' @param obj A bioLOGIC object
#' @export

setGeneric(
    name = "setMountingPoint",
    def = function(obj) {
        if (dir.exists("/Volumes/babs/working/boeings/")) {
            hpcMount <- "/Volumes/babs/working/boeings/"
        } else if (dir.exists("Y:/working/boeings/")) {
            hpcMount <- "Y:/working/boeings/"
        } else if (dir.exists("/camp/stp/babs/working/boeings/")) {
            hpcMount <- "/camp/stp/babs/working/boeings/"
        } else {
            hpcMount <- ""
        }

        obj@parameterList$hpcMount <- hpcMount


        return(obj)
    }
)

## setMountingPoint                                                          ##
###############################################################################


###############################################################################
## setAnalysisPaths                                                          ##

#' @title setAnalysisPaths
#'
#' @description Method to set analysis paths
#' @param obj A bioLOGIC data object
#' @export

setGeneric(
    name = "setAnalysisPaths",
    def = function(obj) {
        obj@parameterList$AlignSampleDir <- paste0(obj@parameterList$workdir, "RSEM/Ensembl")
        obj@parameterList$AlignOutputEnsDir <- paste0(obj@parameterList$workdir, "RSEM/Ensembl/")
        obj@parameterList$FASTQCdir <- paste0(obj@parameterList$workdir, "FASTQC/")
        obj@parameterList$logDir <- paste0(obj@parameterList$workdir, "logs/")
        obj@parameterList$DEseq2Dir <- paste0(obj@parameterList$workdir, "DESeq2/")
        return(obj)
    }
)


## setAnalysisPaths                                                          ##
###############################################################################

###############################################################################
## setDataBaseParameters                                                     ##

#' @title setDataBaseParameters
#'
#' @description Method to set base parameters
#' @param obj A bioLOGIC data object
#' @export

setGeneric(
    name = "setDataBaseParameters",
    def = function(obj) {
        ## Primary data table
        # obj@dbDetailList$primDataDB <- paste0(
        #    substr(obj@parameterList$project_id, 1,3),
        #    "_data"
        # )

        obj@parameterList$rnaseqdbTableName <- paste0(
            obj@parameterList$project_id,
            "_",
            obj@parameterList$experiment.type,
            "_table"
        )

        ## Lab table ##
        # obj@parameterList$lab.categories.table <- paste0(
        #    substr(obj@parameterList$project_id,1,2),
        #    "_lab_categories"
        # )

        ## PCA table ##
        obj@parameterList$PCAdbTableName <- paste0(
            obj@parameterList$project_id,
            "_PCA"
        )

        ## Cat reference tables ##
        obj@parameterList$cat.ref.db.table <- paste0(
            obj@parameterList$project_id,
            "_cat_reference_db_table"
        )

        obj@parameterList$cat.ref.db <- obj@dbDetailList$primDataDB

        obj@parameterList$enriched.categories.dbTableName <- paste0(
            obj@parameterList$project_id,
            "_enriched_categories_table"
        )
        return(obj)
    }
)


## setDataBaseParameters                                                     ##
###############################################################################


###############################################################################
## createGeneNameTable                                                       ##

#' @title createGeneNameTable
#'
#' @description Method to define genome and genename tables
#' @param obj A bioLOGIC data object
#' @import biomaRt
#' @export

## Essential columns
# primaryAlignmentGeneID/ENSMUSG, geneIDcolumn/mgi_symbol, gene_description
## Optional columns
# "gene_type"
# "associated_gene_name" "gene_description"     "Gene.description"
# "entrezgene"           "uniprot"              "hgnc_symbol"


setGeneric(
    name = "createGeneNameTable",
    def = function(obj,
                   biomart = "ENSEMBL_MART_ENSEMBL",
                   genomeDir = "/camp/svc/reference/Genomics/babs",
                   selString = "mmusculus_gene_ensembl",
                   host = "http://jan2019.archive.ensembl.org",
                   primaryAlignmentGeneID = "ENSMUSG",
                   geneIDcolumn = "mgi_symbol") {
        ensembl_mart <- biomaRt::useMart(biomart, host = host)

        ensembl_dataset <- biomaRt::useDataset(selString, mart = ensembl_mart)

        selected_attributes <- c(
            # "ensembl_transcript_id",
            "ensembl_gene_id",
            "external_gene_name",
            "strand",
            "chromosome_name",
            "start_position",
            "end_position",
            "gene_biotype",
            "description"
            # "transcript_biotype"
        )

        data <- biomaRt::getBM(
            attributes = selected_attributes,
            mart = ensembl_dataset,
            useCache = FALSE
        )

        names(data) <- gsub("ensembl_gene_id", primaryAlignmentGeneID, names(data))
        names(data) <- gsub("external_gene_name", geneIDcolumn, names(data))
        names(data) <- gsub("^description$", "gene_description", names(data))
        names(data) <- gsub("^gene_biotype$", "gene_type", names(data))

        ## Create human/mouse gene name translation table if the species is not human ##
        if (selString != "hsapiens_gene_ensembl") {
            ensembl_mart_hs <- biomaRt::useMart(biomart, host = host, dataset = "hsapiens_gene_ensembl")

            annot_table <- biomaRt::getLDS(
                mart = ensembl_dataset,
                attributes = c("external_gene_name"),
                martL = ensembl_mart_hs,
                attributesL = c("external_gene_name")
            )

            names(annot_table) <- c(geneIDcolumn, "hgnc_symbol")

            annot_table <- annot_table[annot_table[, geneIDcolumn] %in% data[, geneIDcolumn], ]

            ## deal with empty entries ##
            data[["h"]] <- data[, geneIDcolumn]
            data[data[, geneIDcolumn] == "", geneIDcolumn] <- data[data[, geneIDcolumn] == "", primaryAlignmentGeneID]

            data <- dplyr::full_join(
                data,
                annot_table,
                by = geneIDcolumn
            )
            data[is.na(data)] <- ""
            data[, geneIDcolumn] <- data$h
            data$h <- NULL

            data[is.na(data)] <- ""
        }

        return(data)
    }
)
## createGeneNameTable                                                       ##
###############################################################################


###############################################################################
## setGenomeAndGeneNameTable                                            ##

#' @title setGenomeAndGeneNameTable
#'
#' @description Method to define genome and genename tables
#' @param obj A bioLOGIC data object
#' @param genome Genome ID, e.g. GRCm38
#' @param primaryAlignmentGeneID
#' @param release
#' @param path2GeneIDtable
#' @param GTFfile
#' @param genomeFa
#' @param genomeFai
#' @param rRNAfile
#' @param geneIDcolumn
#' @param refFlatFile
#' @param ribosomalIntervalList
#' @param genomeidx
#' @param bowtieGenomeidx
#' @export

setGeneric(
    name = "setGenomeAndGeneNameTable",
    def = function(obj,
                   # genomeDir="/camp/svc/reference/Genomics/babs"),
                   genome = "GRCm38",
                   primaryAlignmentGeneID = "ENSMUSG",
                   release = NULL,
                   path2GeneIDtable = "paste0(obj@parameterList$hpcMount, 'Projects/reference_data/gene_id_annotation_files/','20171206.release-89.mm.ENSMUSG.mgi.entrez.uniprot.description.hgnc.table.txt')",
                   GTFfile = "paste0('/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/',obj@parameterList$release,'/gtf/Mus_musculus.GRCm38.', releaseID, '.rnaseqc.gtf')",
                   genomeFa = "paste0('/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/',obj@parameterList$release,'/genome/Mus_musculus.GRCm38.dna_sm.toplevel.fa')",
                   genomeFai = "paste0('/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/',obj@parameterList$release,'/genome/Mus_musculus.GRCm38.dna_sm.toplevel.fai')",
                   rRNAfile = "paste0('/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/', obj@parameterList$release, '/gtf/Mus_musculus.GRCm38.',releaseID,'.rRNA.list')",
                   geneIDcolumn = "mgi_symbol",
                   bedFile = "paste0('/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/', obj@parameterList$release,'/gtf/Mus_musculus.GRCm38.',releaseID,'.bed')",
                   refFlatFile = NULL,
                   ribosomalIntervalList = NULL,
                   genomeidx = NULL,
                   bowtieGenomeidx = NULL) {
        obj@parameterList$genome <- genome
        obj@parameterList$primaryAlignmentGeneID <- primaryAlignmentGeneID
        obj@parameterList$release <- release
        obj@parameterList$path2GeneIDtable <- path2GeneIDtable
        obj@parameterList$GTFfile <- GTFfile
        obj@parameterList$genomeFa <- genomeFa
        obj@parameterList$genomeFai <- genomeFai
        obj@parameterList$rRNAfile <- rRNAfile
        obj@parameterList$geneIDcolumn <- geneIDcolumn
        obj@parameterList$bedFile <- bedFile
        obj@parameterList$refFlatFile <- refFlatFile
        obj@parameterList$ribosomalIntervalList <- ribosomalIntervalList
        obj@parameterList$genomeidx <- genomeidx
        obj@parameterList$bowtieGenomeidx <- bowtieGenomeidx
        return(obj)
    }
)

## setDataBaseParameters                                                     ##
###############################################################################

###############################################################################
## setCrickGenomeAndGeneNameTable                                            ##

#' @title setCrickGenomeAndGeneNameTable
#'
#' @description Method to define genome and genename tables
#' @param obj A bioLOGIC data object
#' @export

setGeneric(
    name = "setCrickGenomeAndGeneNameTable",
    def = function(obj, genomeDir = "/camp/svc/reference/Genomics/babs") {
        releaseID <- gsub("release-", "", obj@parameterList$release)
        ## Set referemce file, gtf file ##
        if (obj@parameterList$species == "mus_musculus") {
            obj@parameterList$genome <- "GRCm38"
            obj@parameterList$primaryAlignmentGeneID <- "ENSMUSG"

            if (obj@parameterList$release == "release-89") {
                obj@parameterList$path2GeneIDtable <- paste0(
                    obj@parameterList$hpcMount,
                    "Projects/reference_data/gene_id_annotation_files/",
                    "20171206.release-89.mm.ENSMUSG.mgi.entrez.uniprot.description.hgnc.table.txt"
                )
            } else {
                stop("No valid gene reference file specified")
            }


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.",
                releaseID,
                ".rnaseqc.gtf"
            )

            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/genome/Mus_musculus.GRCm38.dna_sm.toplevel.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/genome/Mus_musculus.GRCm38.dna_sm.toplevel.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "mgi_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$bowtieGenomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Mus_musculus.GRCm38.dna_sm.toplevel"
            )
        } else if (obj@parameterList$species == "homo_sapiens") {
            obj@parameterList$genome <- "GRCh38"
            obj@parameterList$primaryAlignmentGeneID <- "ENSG"

            obj@parameterList$path2GeneIDtable <- paste0(
                obj@parameterList$hpcMount,
                "Projects/reference_data/gene_id_annotation_files/",
                "20171206.release-89.hs.ENSG.mgi.entrez.uniprot.description.mgi.table.txt"
            )


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rnaseqc.gtf"
            )

            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "hgnc_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.interval_list"
            )


            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome_idx/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly"
            )
        } else if (obj@parameterList$species == "danio_rerio") {
            obj@parameterList$genome <- "GRCz10"
            obj@parameterList$primaryAlignmentGeneID <- "ENSDARG"
            obj@parameterList$path2GeneIDtable <- paste0(
                obj@parameterList$hpcMount,
                "Projects/reference_data/gene_id_annotation_files/",
                "20180724.release-89.dr.ENSDARG.hgnc.description.table.txt"
            )


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".rnaseqc.gtf"
            )


            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/genome/Danio_rerio.GRCz10.dna_sm.toplevel.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/genome/Danio_rerio.GRCz10.dna_sm.toplevel.fa.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "dr_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "/gtf/Danio_rerio.GRCz10.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/danio_rerio/ensembl/GRCz10/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Danio_rerio.GRCz10.dna_sm.toplevel."
            )
        } else if (obj@parameterList$species == "gallus_gallus") {
            obj@parameterList$genome <- "GRCg6a"
            obj@parameterList$primaryAlignmentGeneID <- "ENSGALG"
            obj@parameterList$path2GeneIDtable <- paste0(
                obj@parameterList$hpcMount,
                "Projects/reference_data/gene_id_annotation_files/",
                "2021.ENSGALG.biomart.plus.hgnc.txt"
            )


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".rnaseqc.gtf"
            )


            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/genome/Gallus_gallus.GRCg6a.dna_sm.toplevel.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/genome/Gallus_gallus.GRCg6a.dna_sm.toplevel.fa.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "gg_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "/gtf/Gallus_gallus.GRCg6a.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Gallus_gallus.GRCg6a.dna_sm.toplevel."
            )
        } else if (obj@parameterList$species == "homo_sapiens") {
            obj@parameterList$genome <- "GRCh38"
            obj@parameterList$primaryAlignmentGeneID <- "ENSG"

            obj@parameterList$path2GeneIDtable <- paste0(
                obj@parameterList$hpcMount,
                "Projects/reference_data/gene_id_annotation_files/",
                "20171206.release-89.hs.ENSG.mgi.entrez.uniprot.description.mgi.table.txt"
            )


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rnaseqc.gtf"
            )

            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "hgnc_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/gtf/Homo_sapiens.GRCh38.", releaseID, ".rRNA.interval_list"
            )


            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/homo_sapiens/ensembl/GRCh38/",
                obj@parameterList$release,
                "/genome_idx/bowtie2/Homo_sapiens.GRCh38.dna_sm.primary_assembly"
            )
        } else if (obj@parameterList$species == "drosophila_melanogaster") {
            obj@parameterList$genome <- "BDGP6"
            obj@parameterList$primaryAlignmentGeneID <- "ENSVDME"
            ## To be changed
            obj@parameterList$path2GeneIDtable <- paste0(
                obj@parameterList$hpcMount,
                "Projects/reference_data/gene_id_annotation_files/",
                "20190611.release-89.mm.ENSDMELG.hgnc.uniprot.description.table.txt"
            )


            obj@parameterList$GTFfile <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".rnaseqc.gtf"
            )


            obj@parameterList$genomeFa <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/genome/Drosophila_melanogaster.BDGP6.dna_sm.toplevel.fa"
            )

            obj@parameterList$genomeFai <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/genome/Drosophila_melanogaster.BDGP6.dna_sm.toplevel.fa.fai"
            )

            obj@parameterList$rRNAfile <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".rRNA.list"
            )

            obj@parameterList$geneIDcolumn <- "Dmel_symbol"

            obj@parameterList$bedFile <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".bed"
            )

            obj@parameterList$refFlatFile <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".rRNA.refflat"
            )

            obj@parameterList$ribosomalIntervalList <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "/gtf/Drosophila_melanogaster.BDGP6.", releaseID, ".rRNA.interval_list"
            )

            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Drosophila_melanogaster.BDGP6.dna_sm.toplevel."
            )
        } else {
            stop(" No valid species specified in the parameterList.")
        }


        ## Set genome index ##
        obj@parameterList$genomeIndex <- paste0(
            genomeDir,
            "/",
            obj@parameterList$species,
            "/ensembl/",
            obj@parameterList$genome,
            "/",
            obj@parameterList$release,
            "/genome_idx/rsem/star/",
            obj@parameterList$read.length,
            "/genome"
        )

        return(obj)
    }
)


## setCrickGenomeAndGeneNameTable                                            ##
###############################################################################

###############################################################################
## Create required folders                                                   ##
#' @title createAnalysisFolders
#'
#' @description Method to create the analysis folder
#' @param obj A bioLOGIC data object
#' @export

setGeneric(
    name = "createAnalysisFolders",
    def = function(obj) {
        obj@parameterList$datadir <- paste0(
            obj@parameterList$folder,
            "basedata/"
        )

        ## Create basedata folder ##
        obj@parameterList$localDataDir <- paste0(
            obj@parameterList$folder,
            "basedata/"
        )

        if (!dir.exists(obj@parameterList$localDataDir)) {
            dir.create(obj@parameterList$localDataDir)
        }

        ## Create workdir ##
        obj@parameterList$workdir <- paste0(
            obj@parameterList$folder,
            "workdir/"
        )

        obj@parameterList$localWorkDir <- paste0(
            obj@parameterList$folder,
            "workdir/"
        )

        if (!dir.exists(obj@parameterList$localWorkDir)) {
            dir.create(obj@parameterList$localWorkDir)
        }

        ## Create fastq dir ##
        obj@parameterList$fastqDir <- paste0(
            obj@parameterList$folder,
            "FASTQ_files/"
        )

        obj@parameterList$localFastqDir <- paste0(
            obj@parameterList$folder,
            "FASTQ_files/"
        )

        if (!dir.exists(obj@parameterList$localFastqDir)) {
            dir.create(obj@parameterList$localFastqDir)
        }

        ## Create outputdir ##
        obj@parameterList$outputDir <- paste0(
            obj@parameterList$folder,
            "outputs/"
        )

        if (!dir.exists(obj@parameterList$outputDir)) {
            dir.create(obj@parameterList$outputDir)
        }

        ## Create design file name ##
        obj@parameterList$designFN <- paste0(
            obj@parameterList$project_id,
            ".design.file.txt"
        )

        return(obj)
    }
)

##                                                                           ##
###############################################################################

###############################################################################
## Add annotation                                                            ##
#' @title addGeneAnnotation
#'
#' @description Method to add a gene annotation
#' @param addUniprotColumn Boolean: Adding a uniprot column?
#' @param obj A bioLOGIC data object
#' @param geneIDfn GeneID definiton file. Expected columns: primaryAlignmentGeneID, geneIDcolumn optional addition: hgnc_symbol, gene_description, gene_type
#' @export

setGeneric(
    name = "addGeneAnnotation",
    def = function(obj,
                   geneIDfn = NULL,
                   addUniprotColumn = FALSE) {
        if (is.null(obj@parameterList$path2GeneIDtable)) {
            obj@parameterList[["path2GeneIDtable"]] <- geneIDfn
        }

        dfAnno <- read.delim(
            obj@parameterList$path2GeneIDtable,
            header = TRUE,
            sep = "\t",
            stringsAsFactors = FALSE
        )

        dfAnno$for_GSEA_gene_chip <- NULL
        dfAnno$Gene.name <- NULL
        dfAnno$Gene.type <- NULL
        dfAnno$Gene_description <- NULL


        obj@dfGeneAnnotation <- dfAnno

        return(obj)
    }
)


## End: Create Excel Workbook                                                ##
###############################################################################

###############################################################################
## assembleBiologicProject                                                   ##


#' @title assembleBiologicProject
#'
#' @description This function creates a settings file for a biologic data visualization project.
#' @param genome Genome ID, e.g. GRCm38
#' @param primaryAlignmentGeneID
#' @param release
#' @param path2GeneIDtable
#' @param GTFfile
#' @param genomeFa
#' @param genomeFai
#' @param rRNAfile
#' @param geneIDcolumn
#' @param refFlatFile
#' @param ribosomalIntervalList
#' @param genomeidx
#' @param bowtieGenomeidx
#' @param excelList A list of dataframes
#' @param outPutFN A output filepath/filename
#' @param designFN Path to a design file.
#' @param modelFN Path to DGE model file
#' @param NFcoreSettingsFN Path to NF core settings file.
#' @param countTableFN Path to count table
#' @param TpmTableFN Path to TPM table
#' @param PcaFN Path to PCA table
#' @param mostVariableFeaturesFN Path to most variable featurs file
#' @param calculate_DGE If DGE instructions are present in the desing file, calculate
#' @param calculate_LRT If LRT instructions are present in the desing file, calculate
#' @param DEseq2External_DGE Folder in which external res(dds) results are kept
#' @param DEseq2External_LRT Folder in which external res(dds) results are kept
#' @param projectFolder Path to project folder
#' @param experiment_id Experiment ID
#' @param title Experiment title
#' @param subtitle Experiment subtitle - usually labnane - lead scientis
#' @param abstract Abstract
#' @param project_name Project name
#' @param lims.id LIMS ID to retrieve meta data
#' @param labname Labname
#' @param NtopGenes Ntopgenes to use for PCA
#' @param corGeneVec Vector with genes to calculate correlations for
#' @param experiment.type Experiment type:  options: "bulk_rna_seq", "sc_rna_seq", "mi_rna_seq"
#' @param species Species. Options: "homo_sapiens", "mus_musculus", "drosophila_melongaster", "daniero_rerio"
#' @param release Ensembl release used for annotations. Option: "release-89",
#' @param count.table.headline String to be displayed in count table headlines
#' @param count.table.sidelabel String to be displayed as count table sidelabel
#' @param heatmap.headline.text Heatmap headline text
#' @param designTScol Column name of a numeric column in the design file
#' @param timecourse.units Timecourse units
#' @param primDataDB Primary database
#' @param db.user Database username
#' @param host Database host IP
#' @param lab.categories.table Lab categories table
#' @param HGtestEnrichmentGmtFile HGtestEnrichmentGmtFile vector
#' @param GSEAtestEnrichmentGmtFile GSEAtestEnrichmentGmtFile vector
#' @param pathToSeqStorageFolder Vector of paths to folders to Crick sequencing storage. Make sure the last character is a /
#' @param stranded Boolean
#' @param read.length default 100bp
#' @param paired.end Boolean
#' @param pathToRSEMresultsFiles pathToRSEMresultsFiles
#' @param dfRef Dataframe for reference files
#' @export
#'

assembleBiologicProject <- function(
  genome = NULL,
  primaryAlignmentGeneID = NULL,
  release = "release-89",
  species = NULL,
  path2GeneIDtable = NULL,
  GTFfile = NULL,
  genomeFa = NULL,
  genomeFai = NULL,
  rRNAfile = NULL,
  geneIDcolumn = NULL,
  refFlatFile = NULL,
  ribosomalIntervalList = NULL,
  genomeidx = NULL,
  bowtieGenomeidx = NULL,
  designFN = NULL,
  modelFN = NULL,
  NFcoreSettingsFN = NULL,
  countTableFN = NULL,
  TpmTableFN = NULL,
  PcaFN = NULL,
  mostVariableFeaturesFN = NULL,
  calculate_DGE = TRUE,
  calculate_LRT = TRUE,
  DEseq2External_DGE = NULL,
  DEseq2External_LRT = NULL,
  projectFolder = NULL,
  experiment_id = NULL,
  title = NULL,
  subtitle = NULL,
  abstract = NULL,
  project_name = NULL,
  lims.id = NULL,
  labname = NULL,
  NtopGenes = NULL,
  corGeneVec = NULL,
  experiment.type = NULL,
  count.table.headline = "TPM-values for all Samples",
  count.table.sidelabel = "TPM",
  heatmap.headline.text = "Heatmap: Row-averaged Expr",
  designTScol = NULL,
  timecourse.units = NULL,
  primDataDB = NULL,
  db.user = NULL,
  host = NULL,
  port = 6008,
  lab.categories.table = NULL,
  HGtestEnrichmentGmtFile = NULL,
  GSEAtestEnrichmentGmtFile = NULL,
  pathToSeqStorageFolder = NULL,
  stranded = FALSE,
  read.length = "100bp",
  paired.end = FALSE,
  pathToRSEMresultsFiles = NULL,
  dfRef = NULL,
  biologicSettingsFN = NULL
) {
    ## This function assembles the pipelinelist ##
    pipelineList <- list()

    ## Make sure final character is a slash
    lastChr <- substr(projectFolder, nchar(projectFolder), nchar(projectFolder))
    if (lastChr != "/") {
        projectFolder <- paste0(projectFolder, "/")
    }

    pipelineList[["folder"]] <- projectFolder

    ## Path were the biologic spec file will be kept: ##
    ## Default setting:

    if (is.null(biologicSettingsFN)) {
        pipelineList[["biologicSettingsFN"]] <- paste0(pipelineList[["folder"]], "workdir/bulkRNAseq_workflow/design/biologic.settings.file.csv")
    } else {
        pipelineList[["biologicSettingsFN"]] <- biologicSettingsFN
    }

    ## Project parameters                       ##
    ## This will be the name of the web project ##
    pipelineList[["project_id"]] <- experiment_id

    ## The LIMS ID will be used to retrieve project information
    pipelineList[["lims.id"]] <- lims.id

    ## This is the lab name ##
    pipelineList[["labname"]] <- labname

    ## This is the project under which this experiment will be organised in the db
    ## The project is the umbrella under which several experiments around a similar
    ## topic are organised.
    ## If a project name exists, this new experiment will be added to that umbrella
    ## project. If the project does not exists, it will be created.

    pipelineList[["project_name"]] <- project_name

    ## Parameters for the experiment
    ## If the parameters title, subtitle and abstract are set to NULL,
    ## they'll be filled automatically based on the LIMS ID
    pipelineList[["Documentation Parameter"]] <- ""
    pipelineList[["title"]] <- title
    pipelineList[["subtitle"]] <- subtitle
    pipelineList[["abstract"]] <- abstract

    #############################################################################
    ## Parameters if alignment is required                                     ##

    pipelineList[["genome"]] <- genome
    pipelineList[["primaryAlignmentGeneID"]] <- primaryAlignmentGeneID
    pipelineList[["species"]] <- species
    pipelineList[["release"]] <- release
    pipelineList[["path2GeneIDtable"]] <- path2GeneIDtable
    pipelineList[["GTFfile"]] <- GTFfile
    pipelineList[["genomeFa"]] <- genomeFa
    pipelineList[["genomeFai"]] <- genomeFai
    pipelineList[["rRNAfile"]] <- rRNAfile
    pipelineList[["geneIDcolumn"]] <- geneIDcolumn
    pipelineList[["ribosomalIntervalList"]] <- ribosomalIntervalList
    pipelineList[["genomeidx"]] <- genomeidx
    pipelineList[["bowtieGenomeidx"]] <- bowtieGenomeidx

    ## Done                                                                    ##
    #############################################################################

    ## Mumber of genes to consider as most variable ##
    pipelineList[["NtopGenes"]] <- NtopGenes

    ## Genes to calculate a correlaiton coefficient for:
    pipelineList[["corGeneVec"]] <- corGeneVec

    # options: "bulk_rna_seq", "sc_rna_seq", "mi_rna_seq"
    pipelineList[["experiment.type"]] <- experiment.type

    ## This should be the reference transcriptome ##
    ## options for pipelineList[["species"]]
    ## "homo_sapiens", "mus_musculus", "drosophila_melongaster", "daniero_rerio"


    ###############################################################################
    ## Display parameters                                                        ##
    pipelineList[["count.table.headline"]] <- count.table.headline
    pipelineList[["count.table.sidelabel"]] <- count.table.sidelabel
    pipelineList[["heamap.headline.text"]] <- heatmap.headline.text
    ##                                                                           ##
    ###############################################################################

    ###############################################################################
    ## Timecourse section: Set entries to NULL if not a timecourse experiment    ##

    ## designTScol entry needs to be present as column name in the design file
    pipelineList[["designTScol"]] <- designTScol
    # Default setting
    # pipelineList[["designTScol"]] <- NULL

    # pipelineList[["timecourse.units"]] <- "Embryonic Day"
    ## Default: pipelineList[["timecourse.units"]] <- NULL

    pipelineList[["timecourse.units"]] <- timecourse.units
    ## Default:
    # pipelineList[["timecourse.units"]] <- NULL

    ## End timecourse section                                                    ##
    ###############################################################################

    ###############################################################################
    ## Set database parameters                                                   ##

    ## Reference data selections
    pipelineList[["Database Parameters	"]] <- ""

    ## Enter lab database name here
    ## One database per lab
    ## Naming convention: Initials of the lab head followed by l for lab
    ## For the dimitris anastasiou lab it would be dal_data, but you can also
    ## chose anastasioud_data, if you prefer.

    pipelineList[["primDataDB"]] <- primDataDB

    ## These three can be left pre-set
    pipelineList[["ref.cat.db"]] <- "reference_categories_db_new"

    ## Default settings
    pipelineList[["db.user"]] <- db.user
    pipelineList[["host"]] <- host
    pipelineList[["port"]] <- port

    ## Add lab categories table, if available.
    ## The current format for lab category tables is [lab head initials]_lab_categories
    pipelineList[["lab.categories.table"]] <- lab.categories.table
    ## Default if no lab database table is available
    # pipelineList[["lab.categories.table"]] <- NULL

    ## Set additional reference tables ##
    ## Default settings:
    if (is.null(dfRef)) {
        dfRef <- cbind(
            c(
                "Hallmark Signatures",
                "Pathways",
                "GO-BP",
                "GO-MF",
                "TF Motifs",
                "Protein Complexes",
                "Immunologic Signatures",
                "LINCS Down",
                "LINCS Up",
                "Cell Type Signatures",
                "Cell Type Signatures"
            ),
            c(
                "mysigdb_h_hallmarks",
                "mysigdb_c2_1329_canonical_pathways",
                "mysigdb_c5_BP",
                "mysigdb_c5_MF",
                "TRANSFAC_and_JASPAR_PWMs",
                "networkcategories",
                "mysigdb_c7_immunologic_signatures",
                "LINCS_L1000_Chem_Pert_down",
                "LINCS_L1000_Chem_Pert_up",
                "mysigdb_sc_sig",
                "cibersort_L22"
            )
        )
    }

    dfRef <- cbind(
        rep("referenceTableListDB", nrow(dfRef)),
        dfRef
    )


    pipelineList[["ReferenceTable"]] <- dfRef

    ## Parameters that might be set automatically at the Crick, when information
    # is available via asf.

    ###############################################################################
    ## Specify GSEA and HG gmt enrichment files                                  ##
    ## gmt files are assumed to be in human nomanclature                         ##
    pipelineList[["HGtestEnrichmentGmtFile"]] <- HGtestEnrichmentGmtFile

    pipelineList[["GSEAtestEnrichmentGmtFile"]] <- GSEAtestEnrichmentGmtFile

    ##                                                                           ##
    ###############################################################################

    pipelineList[["designFN"]] <- designFN

    pipelineList[["modelFN"]] <- modelFN

    pipelineList[["NFcoreSettingsFN"]] <- NFcoreSettingsFN


    ## Specify the folders in which FASTQ sequencing files are located
    ## If specified, make sure that pathToSeqStorageFolder has a backslash at the end
    pipelineList[["pathToSeqStorageFolder"]] <- pathToSeqStorageFolder

    ## Default setting if no alignment is required:
    # pipelineList[["pathToSeqStorageFolder"]] <- NULL
    pipelineList[["stranded"]] <- stranded
    pipelineList[["read.length"]] <- read.length

    ## Legacy Alignment parameters ##

    pipelineList[["paired.end"]] <- paired.end
    pipelineList[["scriptVec"]] <- as.vector(NULL, mode = "character")
    pipelineList[["AlignFASTQcolumn"]] <- "sample.id"

    pipelineList[["ModuleFASTQC"]] <- "module load FastQC/0.11.5-Java-1.8.0_92"
    pipelineList[["ModuleTrimGalore"]] <- "Trim_Galore/0.4.2-foss-2016b"
    pipelineList[["TrimGaloreMinLength"]] <- 25
    pipelineList[["TrimGaloreMinQuality"]] <- 20


    ###############################################################################
    ## End sequencig section                                                     ##
    ###############################################################################

    ###############################################################################
    ## Add path to RSEM count file                                               ##

    pipelineList[["pathToRSEMresultsFiles"]] <- pathToRSEMresultsFiles


    pipelineList[["countTableFN"]] <- countTableFN

    pipelineList[["TpmTableFN"]] <- TpmTableFN

    pipelineList[["PcaFN"]] <- PcaFN

    pipelineList[["mostVariableFeaturesFN"]] <- mostVariableFeaturesFN

    pipelineList[["DEseq2External_DGE"]] <- DEseq2External_DGE
    pipelineList[["DEseq2External_LRT"]] <- DEseq2External_LRT

    ## Set to false if no DGE results specified in the design file are to be
    # calculated.
    pipelineList[["calculate_DGE"]] <- calculate_DGE
    pipelineList[["calculate_LRT"]] <- calculate_LRT

    ###############################################################################
    ## Create parameter File                                                     ##

    ## To create pipelineJSON, remove reference list ##
    dfRefTab <- data.frame(pipelineList[["ReferenceTable"]])

    # pipelineList[["ReferenceTable"]] <- NULL

    # pipelineJson <- jsonlite::toJSON(pipelineList)


    maxLength <- max(unlist(lapply(pipelineList, length))) + 1

    if (maxLength <= 3) {
        maxLength <- 3
    }

    for (i in 1:length(pipelineList)) {
        newRow <- c(
            names(pipelineList)[i],
            pipelineList[[i]]
        )

        if (length(newRow) < maxLength) {
            newRow <- c(
                newRow,
                rep("", maxLength - length(newRow))
            )
        }

        if (i == 1) {
            dfObio <- data.frame(t(newRow))
        } else {
            dfObio <- rbind(
                dfObio,
                data.frame(t(newRow))
            )
        }
    }


    if (ncol(dfRefTab) < maxLength) {
        addCols <- maxLength - ncol(dfRefTab)

        for (j in 1:addCols) {
            dfRefTab <- cbind(
                dfRefTab,
                rep("", nrow(dfRefTab))
            )
        }
    }

    dfRefTab <- data.frame(dfRefTab)
    names(dfRefTab) <- names(dfObio)


    dfObio <- dplyr::bind_rows(dfObio, dfRefTab)
    dfObio[is.na(dfObio)] <- ""


    write.table(dfObio, pipelineList[["biologicSettingsFN"]], row.names = FALSE, col.names = FALSE, sep = ",")

    print(paste0("Check settings file ", pipelineList[["biologicSettingsFN"]], " for accuracy."))

    return(pipelineList)
}
