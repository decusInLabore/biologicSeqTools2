## Add to script vector                                                      ##
###############################################################################

###############################################################################
## setMountingPoint                                                          ##
#' Detect the local mount point of the BABS working share
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step
#' (settings module `set.parameters.Rmd`): probes a fixed list of locations at
#' which the BABS `working/boeings` share may be mounted and records the first
#' one that exists in the bioLOGIC object.
#'
#' @param obj A [bioLOGIC-class] object. Only `obj@parameterList` is modified.
#' @return The input `bioLOGIC` object with `obj@parameterList$hpcMount` set to
#'   `"/Volumes/babs/working/boeings/"`, `"Y:/working/boeings/"`,
#'   `"/camp/stp/babs/working/boeings/"` or `""` (none found). All other slots
#'   and list elements are unchanged.
#' @details
#' * The three candidate directories are tested in the order above with
#'   [dir.exists()]; the first existing one wins, otherwise `""` is used.
#' * `hpcMount` is later used as a path prefix, e.g. by
#'   [setCrickGenomeAndGeneNameTable()] to build `path2GeneIDtable`.
#' @section Side effects:
#'   Reads the file system only ([dir.exists()]). No files are written, nothing
#'   is printed, no global variables are read.
#' @note The candidate paths are hard-coded (macOS, Windows and CAMP mounts of a
#'   personal working directory); where none exists `hpcMount` silently becomes
#'   `""` and later relative paths are resolved against the working directory.
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::setMountingPoint(Obio)
#' Obio@parameterList$hpcMount
#' }
#' @seealso [setAnalysisPaths()], [setCrickGenomeAndGeneNameTable()],
#'   [createAnalysisFolders()], [bioLOGIC-class]
#' @family project setup functions
#' @export

setGeneric(
    name = "setMountingPoint",
    def = function(obj) {
        ## First existing mount point wins (macOS, Windows, CAMP) ##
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

#' Set alignment, QC, log and DESeq2 sub-directory paths
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step:
#' derives the standard analysis sub-directory paths from
#' `obj@parameterList$workdir` and stores them in `obj@parameterList`. The
#' directories are not created.
#'
#' @param obj A [bioLOGIC-class] object. `obj@parameterList$workdir` must be set
#'   (normally by [createAnalysisFolders()] or the settings file) and must end
#'   with a `/`.
#' @return The input `bioLOGIC` object with these `obj@parameterList` elements
#'   set (all character, built with [paste0()] from `workdir`):
#'   * `AlignSampleDir`: `<workdir>RSEM/Ensembl` (no trailing slash)
#'   * `AlignOutputEnsDir`: `<workdir>RSEM/Ensembl/`
#'   * `FASTQCdir`: `<workdir>FASTQC/`
#'   * `logDir`: `<workdir>logs/`
#'   * `DEseq2Dir`: `<workdir>DESeq2/`
#' @details
#' * Pure string concatenation; no check that `workdir` exists or ends in `/`.
#' * If `workdir` is `NULL` the elements become the bare suffixes, e.g.
#'   `"FASTQC/"` (relative to the working directory).
#' @section Side effects:
#'   None. No files or directories are created, nothing is printed.
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::setMountingPoint(Obio)
#' Obio <- biologicSeqTools2::setAnalysisPaths(Obio)
#' Obio@parameterList$DEseq2Dir
#' }
#' @seealso [createAnalysisFolders()], [setMountingPoint()]
#' @family project setup functions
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

#' Set project-specific database table names
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step:
#' derives the names of the per-project database tables (main data table, PCA
#' table, category reference table, enriched categories table) from the project
#' ID and stores them in `obj@parameterList`. No database is contacted.
#'
#' @param obj A [bioLOGIC-class] object with `obj@parameterList$project_id`,
#'   `obj@parameterList$experiment.type` and (optionally)
#'   `obj@dbDetailList$primDataDB` set.
#' @return The input `bioLOGIC` object with these `obj@parameterList` elements
#'   set:
#'   * `rnaseqdbTableName`: `<project_id>_<experiment.type>_table`
#'   * `PCAdbTableName`: `<project_id>_PCA`
#'   * `cat.ref.db.table`: `<project_id>_cat_reference_db_table`
#'   * `cat.ref.db`: copy of `obj@dbDetailList$primDataDB` (element removed if
#'     that is `NULL`)
#'   * `enriched.categories.dbTableName`: `<project_id>_enriched_categories_table`
#' @details
#' * Names are built with [paste0()]; no validation of characters allowed in
#'   MySQL table names is done.
#' @section Side effects:
#'   None. No database connection is opened, nothing is printed.
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::setDataBaseParameters(Obio)
#' Obio@parameterList$rnaseqdbTableName
#' }
#' @seealso [createAnalysisFolders()], [upload.datatable.to.database()]
#' @family project setup functions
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

#' Download a gene annotation table from Ensembl BioMart
#'
#' @description
#' S4 generic (the implementation is held in `def`). Optional Part A helper:
#' retrieves a gene-level annotation table (gene ID, symbol, location, biotype,
#' description) from an Ensembl BioMart archive and, for non-human species, adds
#' the human ortholog symbol (`hgnc_symbol`). The result has the column layout
#' expected for `path2GeneIDtable` files read by [addGeneAnnotation()].
#'
#' @param obj Not used by the implementation (any value, including a
#'   [bioLOGIC-class] object, is accepted and ignored).
#' @param biomart Character. BioMart name passed to [biomaRt::useMart()].
#'   Default `"ENSEMBL_MART_ENSEMBL"`.
#' @param genomeDir Character. Not used by the implementation. Default
#'   `"/camp/svc/reference/Genomics/babs"`.
#' @param selString Character. BioMart dataset of the species, e.g. the default
#'   `"mmusculus_gene_ensembl"`. If it is not `"hsapiens_gene_ensembl"` a human
#'   ortholog column is added.
#' @param host Character. BioMart host URL. Default
#'   `"http://jan2019.archive.ensembl.org"` (Ensembl 95 archive).
#' @param primaryAlignmentGeneID Character. New name for the
#'   `ensembl_gene_id` column, e.g. the default `"ENSMUSG"`.
#' @param geneIDcolumn Character. New name for the `external_gene_name`
#'   column, e.g. the default `"mgi_symbol"`.
#' @return A `data.frame` (not a bioLOGIC object) with one row per gene (more if
#'   a gene has several human orthologs) and columns `<primaryAlignmentGeneID>`,
#'   `<geneIDcolumn>`, `strand`, `chromosome_name`, `start_position`,
#'   `end_position`, `gene_type`, `gene_description` and, for non-human
#'   `selString`, `hgnc_symbol`. In the non-human case all `NA` values are
#'   replaced by `""`.
#' @details
#' * [biomaRt::getBM()] with `useCache = FALSE` retrieves the attributes
#'   `ensembl_gene_id`, `external_gene_name`, `strand`, `chromosome_name`,
#'   `start_position`, `end_position`, `gene_biotype`, `description`; these are
#'   renamed as listed under Value.
#' * Non-human species: human orthologs are retrieved with
#'   [biomaRt::getLDS()] and joined with [dplyr::full_join()] on
#'   `geneIDcolumn`. Empty symbols are temporarily replaced by the gene ID for
#'   the join and restored afterwards (so they stay `""`).
#' @section Side effects:
#'   Network access to the Ensembl BioMart `host` (two marts for non-human
#'   species). No files are written, no global variables are read.
#' @note Requires internet access. Ensembl archive hosts are retired over time
#'   and `getLDS()` is not supported by all archive hosts, so the default call
#'   may fail.
#' @examples
#' \dontrun{
#' dfAnno <- createGeneNameTable(
#'     obj = NULL,
#'     selString = "mmusculus_gene_ensembl",
#'     host = "http://jan2019.archive.ensembl.org",
#'     primaryAlignmentGeneID = "ENSMUSG",
#'     geneIDcolumn = "mgi_symbol"
#' )
#' }
#' @seealso [addGeneAnnotation()], [setCrickGenomeAndGeneNameTable()]
#' @family project setup functions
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

        ## Rename BioMart attributes to the house column names ##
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
            ## Keep the original symbols in column 'h'; empty symbols are replaced by
            ## the gene ID only for the join and restored from 'h' afterwards.
            data[["h"]] <- data[, geneIDcolumn]
            data[data[, geneIDcolumn] == "", geneIDcolumn] <- data[data[, geneIDcolumn] == "", primaryAlignmentGeneID]

            ## One row per (gene, human ortholog) pair: genes can be duplicated here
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

#' Store user-supplied genome and annotation file settings
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step
#' for non-standard references: copies each argument unchanged into the
#' element of the same name in `obj@parameterList`. Use it instead of
#' [setCrickGenomeAndGeneNameTable()] when the reference files are not the
#' Crick BABS defaults.
#'
#' @param obj A [bioLOGIC-class] object.
#' @param genome Character. Genome assembly ID. Default `"GRCm38"`.
#' @param primaryAlignmentGeneID Character. Name of the gene ID column /
#'   Ensembl gene ID prefix. Default `"ENSMUSG"`.
#' @param release Character or `NULL`. Ensembl release, e.g. `"release-89"`.
#'   Default `NULL` (removes `release` from `parameterList`).
#' @param path2GeneIDtable Character. Path to the gene annotation table read by
#'   [addGeneAnnotation()]. The default is a *string that looks like R code*
#'   (`"paste0(obj@parameterList$hpcMount, ...)"`); it is stored verbatim, not
#'   evaluated, and is a placeholder that must be replaced by a real path.
#' @param GTFfile Character. Path to the RNA-SeQC GTF file. Default is an
#'   unevaluated code string placeholder that must be replaced.
#' @param genomeFa Character. Path to the genome FASTA file. Default is an
#'   unevaluated code string placeholder that must be replaced.
#' @param genomeFai Character. Path to the FASTA index. Default is an
#'   unevaluated code string placeholder that must be replaced.
#' @param rRNAfile Character. Path to the rRNA gene list. Default is an
#'   unevaluated code string placeholder that must be replaced.
#' @param geneIDcolumn Character. Name of the gene symbol column. Default
#'   `"mgi_symbol"`.
#' @param bedFile Character. Path to the gene BED file. Default is an
#'   unevaluated code string placeholder that must be replaced.
#' @param refFlatFile Character or `NULL`. Path to the rRNA refFlat file.
#'   Default `NULL`.
#' @param ribosomalIntervalList Character or `NULL`. Path to the Picard rRNA
#'   interval list. Default `NULL`.
#' @param genomeidx Character or `NULL`. Path/prefix of the genome index.
#'   Default `NULL`.
#' @param bowtieGenomeidx Character or `NULL`. Bowtie2 index prefix. Default
#'   `NULL`.
#' @return The input `bioLOGIC` object with `obj@parameterList` elements
#'   `genome`, `primaryAlignmentGeneID`, `release`, `path2GeneIDtable`,
#'   `GTFfile`, `genomeFa`, `genomeFai`, `rRNAfile`, `geneIDcolumn`, `bedFile`,
#'   `refFlatFile`, `ribosomalIntervalList`, `genomeidx` and `bowtieGenomeidx`
#'   set to the argument values. Arguments that are `NULL` *remove* the
#'   corresponding element (list assignment of `NULL`).
#' @details
#' * No argument is evaluated, checked or combined; values are stored as given.
#' * Unlike [setCrickGenomeAndGeneNameTable()], `genomeIndex` is not set.
#' @section Side effects:
#'   None. No files are read or written, nothing is printed.
#' @note The defaults for `path2GeneIDtable`, `GTFfile`, `genomeFa`,
#'   `genomeFai`, `rRNAfile` and `bedFile` are literal code strings, not paths.
#' @examples
#' \dontrun{
#' Obio <- setGenomeAndGeneNameTable(
#'     Obio,
#'     genome = "GRCm38",
#'     primaryAlignmentGeneID = "ENSMUSG",
#'     release = "release-89",
#'     path2GeneIDtable = "/path/to/gene.annotation.table.txt",
#'     GTFfile = "/path/to/Mus_musculus.GRCm38.89.rnaseqc.gtf",
#'     genomeFa = "/path/to/Mus_musculus.GRCm38.dna_sm.toplevel.fa",
#'     genomeFai = "/path/to/Mus_musculus.GRCm38.dna_sm.toplevel.fai",
#'     rRNAfile = "/path/to/Mus_musculus.GRCm38.89.rRNA.list",
#'     geneIDcolumn = "mgi_symbol",
#'     bedFile = "/path/to/Mus_musculus.GRCm38.89.bed"
#' )
#' }
#' @seealso [setCrickGenomeAndGeneNameTable()], [addGeneAnnotation()]
#' @family project setup functions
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
        ## Values are stored verbatim (string defaults are not evaluated);
        ## assigning NULL removes the element from parameterList.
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

#' Set Crick BABS reference genome and annotation paths for a species
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step
#' (settings module `set.parameters.Rmd`): fills in the genome build, gene ID
#' conventions and the paths of all reference files (GTF, FASTA, rRNA lists,
#' BED, refFlat, indices) of the Crick BABS reference store for the species and
#' Ensembl release recorded in the bioLOGIC object.
#'
#' @param obj A [bioLOGIC-class] object. `obj@parameterList` must contain
#'   `species` (one of `"mus_musculus"`, `"homo_sapiens"`, `"danio_rerio"`,
#'   `"gallus_gallus"`, `"drosophila_melanogaster"`), `release` (e.g.
#'   `"release-89"`), `hpcMount` (see [setMountingPoint()]) and `read.length`.
#' @param genomeDir Character. Root of the reference store, used only for
#'   `genomeIndex`. Default `"/camp/svc/reference/Genomics/babs"`.
#' @return The input `bioLOGIC` object with these `obj@parameterList` elements
#'   set: `genome`, `primaryAlignmentGeneID`, `path2GeneIDtable`, `GTFfile`,
#'   `genomeFa`, `genomeFai`, `rRNAfile`, `geneIDcolumn`, `bedFile`,
#'   `refFlatFile`, `ribosomalIntervalList`, `genomeidx`, `genomeIndex`, and
#'   for mouse only `bowtieGenomeidx`.
#' @details
#' * `releaseID` is `release` without the `"release-"` prefix and is used in
#'   file names, e.g. `Mus_musculus.GRCm38.89.rnaseqc.gtf`.
#' * Per species: mouse `GRCm38`/`ENSMUSG`/`mgi_symbol`; human
#'   `GRCh38`/`ENSG`/`hgnc_symbol`; zebrafish `GRCz10`/`ENSDARG`/`dr_symbol`;
#'   chicken `GRCg6a`/`ENSGALG`/`gg_symbol`; fly `BDGP6`/`ENSVDME`/`Dmel_symbol`.
#' * Reference paths are `/camp/svc/reference/Genomics/babs/<species>/ensembl/
#'   <genome>/<release>/...` (hard-coded, independent of `genomeDir`);
#'   `path2GeneIDtable` is `<hpcMount>Projects/reference_data/
#'   gene_id_annotation_files/<file>`.
#' * `genomeIndex` is
#'   `<genomeDir>/<species>/ensembl/<genome>/<release>/genome_idx/rsem/star/<read.length>/genome`.
#' * Mouse requires `release == "release-89"`; otherwise the function stops.
#'   Other species accept any release string.
#' @section Side effects:
#'   None. Paths are not checked for existence, nothing is printed.
#' @note Known inconsistencies kept for output compatibility: for mouse
#'   `genomeidx` is the rRNA interval list path and `bowtieGenomeidx` lacks a
#'   `/` before `genome_idx`; for zebrafish, chicken and fly `genomeidx` is
#'   assigned twice and ends up as a bowtie2 prefix without that `/`;
#'   `bowtieGenomeidx` is only set for mouse; a second `homo_sapiens` branch is
#'   unreachable. An unknown species stops with
#'   `"No valid species specified in the parameterList."`.
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::setMountingPoint(Obio)
#' Obio <- biologicSeqTools2::setAnalysisPaths(Obio)
#' Obio <- biologicSeqTools2::setCrickGenomeAndGeneNameTable(Obio)
#' Obio@parameterList$GTFfile
#' }
#' @seealso [setGenomeAndGeneNameTable()], [setMountingPoint()],
#'   [addGeneAnnotation()]
#' @family project setup functions
#' @export

setGeneric(
    name = "setCrickGenomeAndGeneNameTable",
    def = function(obj, genomeDir = "/camp/svc/reference/Genomics/babs") {
        ## Numeric part of the release for file names: "release-89" -> "89" ##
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

            ## NOTE: genomeidx points to the rRNA interval list (kept as is) ##
            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/mus_musculus/ensembl/GRCm38/",
                obj@parameterList$release,
                "/gtf/Mus_musculus.GRCm38.", releaseID, ".rRNA.interval_list"
            )

            ## NOTE: no "/" between release and "genome_idx" (kept as is) ##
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

            ## Overwrites the genomeidx value above (bowtie2 prefix wins) ##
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

            ## Overwrites the genomeidx value above (bowtie2 prefix wins) ##
            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/gallus_gallus/ensembl/GRCg6a/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Gallus_gallus.GRCg6a.dna_sm.toplevel."
            )
        } else if (obj@parameterList$species == "homo_sapiens") {
            ## Unreachable: duplicate of the homo_sapiens branch above ##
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

            ## Overwrites the genomeidx value above (bowtie2 prefix wins) ##
            obj@parameterList$genomeidx <- paste0(
                "/camp/svc/reference/Genomics/babs/drosophila_melanogaster/ensembl/BDGP6/",
                obj@parameterList$release,
                "genome_idx/bowtie2/Drosophila_melanogaster.BDGP6.dna_sm.toplevel."
            )
        } else {
            stop(" No valid species specified in the parameterList.")
        }


        ## Set genome index ##
        ## STAR/RSEM index below genomeDir, specific to the read length ##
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
#' Create the standard project sub-folders and record their paths
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step
#' (settings module `set.parameters.Rmd`): defines the `basedata/`, `workdir/`,
#' `FASTQ_files/` and `outputs/` sub-folders of the project folder, creates
#' those that do not exist yet and sets the design file name.
#'
#' @param obj A [bioLOGIC-class] object. `obj@parameterList$folder` (project
#'   folder, must exist and end with `/`) and `obj@parameterList$project_id`
#'   must be set.
#' @return The input `bioLOGIC` object with these `obj@parameterList` elements
#'   set:
#'   * `datadir`, `localDataDir`: `<folder>basedata/`
#'   * `workdir`, `localWorkDir`: `<folder>workdir/`
#'   * `fastqDir`, `localFastqDir`: `<folder>FASTQ_files/`
#'   * `outputDir`: `<folder>outputs/`
#'   * `designFN`: `<project_id>.design.file.txt` (file name only, no path)
#' @details
#' * Each directory is created with [dir.create()] (non-recursive) only if
#'   [dir.exists()] is `FALSE`.
#' @section Side effects:
#'   Creates up to four directories below `obj@parameterList$folder`:
#'   `basedata/`, `workdir/`, `FASTQ_files/`, `outputs/`. If `folder` does not
#'   exist, `dir.create()` fails with a warning (not an error).
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::setCrickGenomeAndGeneNameTable(Obio)
#' Obio <- biologicSeqTools2::createAnalysisFolders(
#'     Obio
#' )
#' }
#' @seealso [setAnalysisPaths()], [setDataBaseParameters()],
#'   [assembleBiologicProject()]
#' @family project setup functions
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

        ## dir.create() is not recursive: parameterList$folder must already exist ##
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
#' Read the gene annotation table into the bioLOGIC object
#'
#' @description
#' S4 generic (the implementation is held in `def`). Part A / Part B setup step
#' (settings module `set.parameters.Rmd`): reads the tab-separated gene
#' annotation file given by `obj@parameterList$path2GeneIDtable` (or `geneIDfn`)
#' and stores it in `obj@dfGeneAnnotation`.
#'
#' @param obj A [bioLOGIC-class] object, normally after
#'   [setCrickGenomeAndGeneNameTable()] has set `path2GeneIDtable`.
#' @param geneIDfn Character or `NULL`. Path to a tab-separated annotation file
#'   with a header. Used *only* if `obj@parameterList$path2GeneIDtable` is
#'   `NULL`; otherwise ignored. Expected columns: `<primaryAlignmentGeneID>`,
#'   `<geneIDcolumn>`; optional `hgnc_symbol`, `gene_description`, `gene_type`.
#'   Default `NULL`.
#' @param addUniprotColumn Logical. Not used by the implementation. Default
#'   `FALSE`.
#' @return The input `bioLOGIC` object with `obj@dfGeneAnnotation` set to the
#'   file content (`data.frame`, `stringsAsFactors = FALSE`) without the
#'   columns `for_GSEA_gene_chip`, `Gene.name`, `Gene.type` and
#'   `Gene_description` (if present). If `path2GeneIDtable` was `NULL`,
#'   `obj@parameterList$path2GeneIDtable` is set to `geneIDfn`.
#' @details
#' * The file is read with [utils::read.delim()] as a tab-separated file with a
#'   header row.
#' * No columns are checked for presence.
#' @section Side effects:
#'   Reads the annotation file from disk. Nothing is written or printed.
#' @note If both `path2GeneIDtable` and `geneIDfn` are `NULL` the call fails
#'   in `read.delim()`.
#' @examples
#' \dontrun{
#' # Part B settings module (set.parameters.Rmd)
#' Obio <- biologicSeqTools2::addGeneAnnotation(Obio)
#' head(Obio@dfGeneAnnotation)
#' }
#' @seealso [setCrickGenomeAndGeneNameTable()], [createGeneNameTable()]
#' @family project setup functions
#' @export

setGeneric(
    name = "addGeneAnnotation",
    def = function(obj,
                   geneIDfn = NULL,
                   addUniprotColumn = FALSE) {
        ## geneIDfn is only used when no annotation path has been set before ##
        if (is.null(obj@parameterList$path2GeneIDtable)) {
            obj@parameterList[["path2GeneIDtable"]] <- geneIDfn
        }

        dfAnno <- read.delim(
            obj@parameterList$path2GeneIDtable,
            header = TRUE,
            sep = "\t",
            stringsAsFactors = FALSE
        )

        ## Drop legacy columns if present (no-op for absent columns) ##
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


#' Assemble the project parameter list and write the bioLOGIC settings file
#'
#' @description
#' Part A setup (`PartA_Automatic_Setup.Rmd`): collects all project, reference,
#' display, database and file parameters of a bulk RNA-seq project into a named
#' list and writes it as a comma-separated settings file that is later read to
#' create the bioLOGIC object.
#'
#' @param genome Character or `NULL`. Genome assembly ID, e.g. `"GRCm38"`. Default `NULL`.
#' @param primaryAlignmentGeneID Character or `NULL`. Gene ID column / Ensembl prefix, e.g.
#'   `"ENSMUSG"`. Default `NULL`.
#' @param release Character. Ensembl release used for annotations. Default
#'   `"release-89"`.
#' @param species Character or `NULL`. Species, one of `"homo_sapiens"`, `"mus_musculus"`,
#'   `"danio_rerio"`, `"gallus_gallus"`, `"drosophila_melanogaster"` (see
#'   [setCrickGenomeAndGeneNameTable()]). Default `NULL`.
#' @param path2GeneIDtable Character or `NULL`. Path to the gene annotation table. Default
#'   `NULL`.
#' @param GTFfile Character or `NULL`. Path to the GTF file. Default `NULL`.
#' @param genomeFa Character or `NULL`. Path to the genome FASTA. Default `NULL`.
#' @param genomeFai Character or `NULL`. Path to the FASTA index. Default `NULL`.
#' @param rRNAfile Character or `NULL`. Path to the rRNA gene list. Default `NULL`.
#' @param geneIDcolumn Character or `NULL`. Gene symbol column, e.g. `"mgi_symbol"`.
#'   Default `NULL`.
#' @param refFlatFile Character or `NULL`. Accepted but **not used**: it is not written
#'   to `pipelineList` or the settings file. Default `NULL`.
#' @param ribosomalIntervalList Character or `NULL`. Path to the rRNA interval list.
#'   Default `NULL`.
#' @param genomeidx Character or `NULL`. Genome index path/prefix. Default `NULL`.
#' @param bowtieGenomeidx Character or `NULL`. Bowtie2 index prefix. Default `NULL`.
#' @param designFN Character or `NULL`. Path to the design file. Default `NULL`.
#' @param modelFN Character or `NULL`. Path to the DGE/LRT model file. Default `NULL`.
#' @param NFcoreSettingsFN Character or `NULL`. Path to the nf-core settings file.
#'   Default `NULL`.
#' @param countTableFN Character or `NULL`. Path to the count table. Default `NULL`.
#' @param TpmTableFN Character or `NULL`. Path to the TPM table. Default `NULL`.
#' @param PcaFN Character or `NULL`. Path to an external PCA table. Default `NULL`.
#' @param mostVariableFeaturesFN Character or `NULL`. Path to a most-variable features
#'   file. Default `NULL`.
#' @param calculate_DGE Logical. Calculate the DGE comparisons given in the design
#'   file. Default `TRUE`.
#' @param calculate_LRT Logical. Calculate the LRT tests given in the design file.
#'   Default `TRUE`.
#' @param DEseq2External_DGE Character or `NULL`. Folder with externally computed DESeq2
#'   DGE results. Default `NULL`.
#' @param DEseq2External_LRT Character or `NULL`. Folder with externally computed DESeq2
#'   LRT results. Default `NULL`.
#' @param projectFolder Character. Project folder; a trailing `/` is added if missing.
#'   Required: the default `NULL` makes the function fail.
#' @param experiment_id Character or `NULL`. Experiment ID; stored as `project_id` (name
#'   of the web project). Default `NULL`.
#' @param title Character or `NULL`. Experiment title. Default `NULL`.
#' @param subtitle Character or `NULL`. Experiment subtitle, usually lab name and lead
#'   scientist. Default `NULL`.
#' @param abstract Character or `NULL`. Experiment abstract. Default `NULL`.
#' @param project_name Character or `NULL`. Umbrella project in the database under
#'   which the experiment is organised. Default `NULL`.
#' @param lims.id Character or `NULL`. LIMS ID used to retrieve metadata. Default
#'   `NULL`.
#' @param labname Character or `NULL`. Lab name. Default `NULL`.
#' @param NtopGenes Integer or `NULL`. Number of most variable genes used for PCA.
#'   Default `NULL`.
#' @param corGeneVec Character vector or `NULL`. Genes to calculate correlations for.
#'   Default `NULL`.
#' @param experiment.type Character or `NULL`. One of `"bulk_rna_seq"`, `"sc_rna_seq"`,
#'   `"mi_rna_seq"`. Default `NULL`.
#' @param count.table.headline Character. Count table headline. Default
#'   `"TPM-values for all Samples"`.
#' @param count.table.sidelabel Character. Count table side label. Default `"TPM"`.
#' @param heatmap.headline.text Character. Heatmap headline; stored under the
#'   misspelled name `heamap.headline.text`. Default
#'   `"Heatmap: Row-averaged Expr"`.
#' @param designTScol Character or `NULL`. Name of a numeric (time series) column in
#'   the design file; `NULL` if not a time course. Default `NULL`.
#' @param timecourse.units Character or `NULL`. Time course units, e.g.
#'   `"Embryonic Day"`. Default `NULL`.
#' @param primDataDB Character or `NULL`. Lab database name (convention
#'   `<lab>_data`). Default `NULL`.
#' @param db.user Character or `NULL`. Database user name. Default `NULL`.
#' @param host Character or `NULL`. Database host name or IP. Default `NULL`.
#' @param port Numeric. Database port. Default `6008`.
#' @param lab.categories.table Character or `NULL`. Lab categories table (convention
#'   `<lab head initials>_lab_categories`). Default `NULL`.
#' @param HGtestEnrichmentGmtFile Character vector or `NULL`. GMT file(s) for
#'   hypergeometric enrichment tests (human gene symbols). Default `NULL`.
#' @param GSEAtestEnrichmentGmtFile Character vector or `NULL`. GMT file(s) for GSEA
#'   (human gene symbols). Default `NULL`.
#' @param pathToSeqStorageFolder Character vector or `NULL`. Folders with FASTQ files on
#'   the Crick sequencing storage; each must end with `/`. Default `NULL`.
#' @param stranded Logical. Stranded library. Default `FALSE`.
#' @param read.length Character. Read length label used in index paths. Default
#'   `"100bp"`.
#' @param paired.end Logical. Paired-end sequencing. Default `FALSE`.
#' @param pathToRSEMresultsFiles Character or `NULL`. Path to RSEM result files. Default
#'   `NULL`.
#' @param dfRef Two-column character matrix or `NULL`. Reference category tables:
#'   column 1 display name, column 2 database table name. Default `NULL`
#'   uses 11 built-in tables (MSigDB hallmarks, pathways, GO-BP, GO-MF,
#'   TF motifs, complexes, immunologic, LINCS down/up, cell type signatures
#'   (`mysigdb_sc_sig`, `cibersort_L22`)).
#' @param biologicSettingsFN Character or `NULL`. Output path of the settings CSV. Default
#'   `NULL` gives
#'   `<projectFolder>workdir/bulkRNAseq_workflow/design/biologic.settings.file.csv`.
#' @return A named `list` (`pipelineList`), returned visibly. It contains one
#'   element per non-`NULL` argument (named as the argument, except
#'   `experiment_id` -> `project_id`, `projectFolder` -> `folder`,
#'   `heatmap.headline.text` -> `heamap.headline.text`; `refFlatFile` is
#'   omitted) plus `biologicSettingsFN`, the fixed entries
#'   `"Documentation Parameter"` (`""`), `"Database Parameters<TAB>"` (`""`; the name
#'   ends with a tab character), `ref.cat.db` (`"reference_categories_db_new"`),
#'   `scriptVec` (`character(0)`), `AlignFASTQcolumn` (`"sample.id"`),
#'   `ModuleFASTQC`, `ModuleTrimGalore`, `TrimGaloreMinLength` (25),
#'   `TrimGaloreMinQuality` (20), and `ReferenceTable` (3-column character
#'   matrix: `"referenceTableListDB"`, display name, table name).
#'   Arguments that are `NULL` are absent from the list.
#' @details
#' * List elements are added in a fixed order; `NULL` assignments do not create
#'   elements.
#' * Settings file layout: one row per list element (name followed by its
#'   values), all rows padded with `""` to `maxLength` = 1 + the longest
#'   element (at least 3). `ReferenceTable` is a matrix, so it is written once
#'   flattened (column-wise) in its own row and once more as table rows
#'   appended at the end.
#' * Written with [utils::write.table()] (`sep = ","`, quoted, no row or
#'   column names).
#' @section Side effects:
#'   Writes the settings CSV to `biologicSettingsFN` (default
#'   `<projectFolder>workdir/bulkRNAseq_workflow/design/biologic.settings.file.csv`),
#'   overwriting an existing file; the directory must exist. Prints
#'   `"Check settings file <path> for accuracy."`.
#' @note `refFlatFile` is silently ignored. `projectFolder = NULL` (the default)
#'   stops with "argument is of length zero".
#' @examples
#' \dontrun{
#' # PartA_Automatic_Setup.Rmd
#' pipelineList <- biologicSeqTools2::assembleBiologicProject(
#'     designFN = paste0(projectDir, "scripts/bulkRNAseq_workflow/design/design.table.txt"),
#'     modelFN = paste0(projectDir, "scripts/bulkRNAseq_workflow/design/model.table.txt"),
#'     countTableFN = paste0(projectDir, "data/rsem.count.txt"),
#'     TpmTableFN = paste0(projectDir, "data/dfTPM.txt"),
#'     biologicSettingsFN = paste0(projectDir, "scripts/bulkRNAseq_workflow/design/biologic.settings.file.csv"),
#'     projectFolder = projectDir,
#'     experiment_id = "myproject001",
#'     project_name = "My umbrella project",
#'     lims.id = "myproject001",
#'     labname = "MyLab",
#'     NtopGenes = 500,
#'     experiment.type = "bulk_rna_seq",
#'     species = "mus_musculus",
#'     release = "release-89",
#'     primDataDB = "mylab_data",
#'     db.user = "dbuser",
#'     host = "db-host.example.org",
#'     lab.categories.table = "mylab_lab_categories"
#' )
#' }
#' @seealso [createSettingsFile()], [createNewProject()], [createAnalysisFolders()],
#'   [setCrickGenomeAndGeneNameTable()]
#' @family project setup functions
#' @export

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
    ## projectFolder is required: with NULL the if() below fails ##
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


    ## Each element becomes one CSV row: its name followed by its values, padded
    ## to a common width. ReferenceTable (a matrix) is flattened into one row
    ## here and appended again below as a table.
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


    ## Append the reference table rows below the parameter rows ##
    dfObio <- dplyr::bind_rows(dfObio, dfRefTab)
    dfObio[is.na(dfObio)] <- ""


    ## Quoted, comma-separated, no header; the target directory must exist ##
    write.table(dfObio, pipelineList[["biologicSettingsFN"]], row.names = FALSE, col.names = FALSE, sep = ",")

    print(paste0("Check settings file ", pipelineList[["biologicSettingsFN"]], " for accuracy."))

    return(pipelineList)
}
