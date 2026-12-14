## Done preparing RSEM matrix                                                ##
###############################################################################

#' Append a Picard / RSeQC / RNA-SeQC quality-control script to a bioLOGIC object
#'
#' @description
#' Builds the bash/Slurm script that post-processes the RSEM-STAR genome BAM
#' files of every sample (read groups, sorting, reordering, duplicate marking,
#' indexing) and runs library-complexity, RNA-seq metrics, strandedness and
#' RNA-SeQC quality control followed by MultiQC. Part of the "scripts" stage of
#' the bulk RNA-seq house workflow; it is called by
#' [createbulkRNASeqAnalysisBashScripts()] after [createAlignmentShellScript()].
#' The script is only stored in the object; nothing is executed or written.
#'
#' @param obj A `bioLOGIC` object. The default `"biologic objec"` is a
#'   placeholder string and must be replaced (the function errors on it).
#'   Uses `obj@dfDesign$sample.id` and the `parameterList` entries listed in
#'   Details.
#' @param scriptVecSlot Character(1), default `"scriptVec"`. Name of the
#'   character slot of `obj` the script lines are appended to.
#' @param bamSuffix Character(1), default `"STAR.genome.bam"`. File suffix of
#'   the input BAMs; files are expected as
#'   `<workdir>RSEM/Ensembl/<sample.id>.<bamSuffix>`.
#' @return The modified `bioLOGIC` object:
#'   * slot `scriptVecSlot`: the script appended as a character vector in which
#'     line breaks are separate `"\n"` elements (concatenate with `cat()`);
#'   * `parameterList$RnaSQCbaseDataDir` set to `paste0(workdir, "RSEM/Ensembl")`;
#'   * `parameterList$RnaSQCBamSuffix` set to `bamSuffix`.
#' @details
#' Required `obj@parameterList` entries: `workdir` (ending in `/`),
#' `project_id` (Slurm job name), `stranded`, `paired.end`, `GTFfile`,
#' `rRNAfile`, `genomeFa`. Optional: `refFlatFile`, `ribosomalIntervalList`,
#' `bedFile` (missing/`NULL` is treated as `""`).
#'
#' Steps emitted into the script (each submitted per sample with `sbatch`,
#' echoed to `commands.txt`, followed by a `wait_on_lsf` polling loop on
#' `squeue --name=$project`):
#' * Picard AddOrReplaceReadGroups, SortSam (coordinate), ReorderSam,
#'   MarkDuplicates (`<sample>.d.bam`); intermediate BAMs are removed with `rm`;
#' * samtools index;
#' * Picard EstimateLibraryComplexity;
#' * Picard CollectRnaSeqMetrics, only if both `refFlatFile` and
#'   `ribosomalIntervalList` are non-empty; `STRAND` is
#'   `SECOND_READ_TRANSCRIPTION_STRAND` when `stranded` is `TRUE`, else `NONE`;
#' * RSeQC `infer_experiment.py`, only if `bedFile` is non-empty;
#' * RNA-SeQC 1.1.8 (`-singleEnd` added unless `paired.end`), 48 h limit;
#' * `multiqc <workdir>`.
#'
#' Environment modules are hard-coded (2016b toolchain, Picard 2.1.1,
#' SAMtools 1.3.1, RNA-SeQC 1.1.8 with Java 1.7, MultiQC from a `/camp/`
#' module path).
#' @section Side effects:
#'   None in R (no files written, no printing). The generated script, when run,
#'   creates `logs/`, writes `commands.txt`, deletes intermediate BAM files and
#'   changes into the alignment directory.
#' @note Not exported; call as `biologicSeqTools2:::createRNAseqQCscript()`
#'   or via [createbulkRNASeqAnalysisBashScripts()]. Java temporary
#'   directories are written as the literal relative path `'pwd'/tmp`.
#' @examples
#' \dontrun{
#' Obio <- createRNAseqQCscript(
#'     obj = Obio,
#'     bamSuffix = "STAR.genome.bam",
#'     scriptVecSlot = "scriptVec"
#' )
#' }
#' @seealso [createAlignmentShellScript()], [createbulkRNASeqAnalysisBashScripts()],
#'   [create.rnaseqc.script()] (standalone variant), [add2vec()]
#' @family pipeline scripts functions
#' @keywords internal
setGeneric(
    name = "createRNAseqQCscript",
    def = function(obj = "biologic objec",
                   scriptVecSlot = "scriptVec",
                   bamSuffix = "STAR.genome.bam") {
        ## Record where the RSEM-STAR genome BAMs live and which suffix to pick up;
        ## these two parameterList entries are the only changes to obj besides the script slot.
        obj@parameterList$RnaSQCbaseDataDir <- paste0(
            obj@parameterList$workdir, "RSEM/Ensembl"
        )

        obj@parameterList$RnaSQCBamSuffix <- bamSuffix

        tempShellScriptVector <- as.vector(NULL, mode = "character")

        ## Picard CollectRnaSeqMetrics STRAND value (used only if refFlat + rRNA intervals are set).
        if (obj@parameterList$stranded) {
            strandedness <- "SECOND_READ_TRANSCRIPTION_STRAND"
        } else {
            strandedness <- "NONE"
        }
        ## Order samples so that sortin is > condition > sample.group > sample.id
        # df.design <- df.design[order(df.design$dataseries, df.design$sample.group, df.design$sample.id),]

        samples <- as.vector(
            unique(
                obj@dfDesign[, "sample.id"]
            )
        )

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#!/bin/sh",
            "\n",
            "#Copy this shell script into the project directory and run it from there.",
            "\n",
            "#################################################################################",
            "\n",
            "##Create log directory ##########################################################",
            "\n",
            "if [ ! -d logs ]; then",
            "\n",
            "  mkdir logs",
            "\n",
            "fi",
            "\n",
            "\n",
            "#################################################################################",
            "\n",
            "###VARIABLES#####################################################################",
            "\n",
            "#################################################################################",
            "\n",
            paste0('project="', obj@parameterList$project_id, '"'),
            "\n",
            'projectID=""',
            "\n",
            "#Path to the directory with the BAM files", "\n",
            "#FASTQ files have to be named [sample_name_as_given_in_samples_below]_R1.fastq.gz or [sample_name_as_given_in_samples_below]_R2.fastq.gz", "\n",
            paste0('alignDir="', obj@parameterList$RnaSQCbaseDataDir, '"'), "\n",
            paste0('GTFfile="', obj@parameterList$GTFfile, '"'), "\n",
            # paste0('GTFfile_RNASeQC="', GTFfile.RNASeQC, '"'), '\n',
            paste0('rRNAfile="', obj@parameterList$rRNAfile, '"'),
            "\n",
            "\n",
            paste0('samplesuffix="', bamSuffix, '"'),
            "\n",
            "\n",
            paste0('genome_fa="', obj@parameterList$genomeFa, '"'), "\n"
        )

        ## Build the bash string samples="id1<newline>id2..."; the for loops in the script word-split it.
        for (i in 1:length(samples)) {
            if (i == 1) {
                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    paste0('samples="', samples[i])
                )
            } else {
                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    "\n", samples[i]
                )
            }
        }

        ## Static Picard/samtools block. NB: 'pwd'/tmp is a literal relative path, not a `pwd` substitution.
        tempShellScriptVector <- c(
            tempShellScriptVector,
            '"', "\n",
            "\n",
            "\n",
            "#################################################################################", "\n",
            "##FUNCTIONS######################################################################", "\n",
            "#################################################################################", "\n",
            "\n",
            "wait_on_lsf() { ## wait on jobs{", "\n",
            "sleep 300", "\n",
            "n=`squeue --name=$project  | wc -l`", "\n",
            # n=n-1',
            "\n",
            "while [ $n -ne 1 ]", "\n",
            "do", "\n",
            "n=`squeue --name=$project  | wc -l`", "\n",
            # n=n-1',
            "\n",
            "((z=$n-1))", "\n",
            "#number of running", "\n",
            'echo "$project jobs ($projectID) running: $z"',
            "\n",
            "#number of pending", "\n",
            "sleep 300", "\n",
            "done", "\n",
            "}", "\n",
            "\n",
            "\n",
            "\n",
            "## End of function                                                             ##", "\n",
            "#################################################################################", "\n",
            "\n", "\n",
            "#################################################################################", "\n",
            "# Prere bam files for RNASeQC                                                   #", "\n",
            "#################################################################################", "\n",
            "#################################################################################", "\n",
            "# AddOrReplaceReadGroups                                                        #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="AddOrReplaceReadGroups"', "\n",
            "module load R/3.3.1-foss-2016b-bioc-3.3-libX11-1.6.3", "\n", "\n",
            'echo "module load R/3.3.1-foss-2016b-bioc-3.3-libX11-1.6.3" >> commands.txt', "\n",
            "module load picard/2.1.1-Java-1.8.0_112", "\n", "\n",
            'echo "module load picard/2.1.1-Java-1.8.0_112" >> commands.txt', "\n",
            'echo "redo headers on Tophat bam output"', "\n",
            'echo "#Submitted jobs" >> commands.txt ', "\n",
            '#projectID="headers"', "\n",
            "for sample in $samples", "\n",
            "   do ", "\n",
            '      echo "java -jar ${EBROOTPICARD}/picard.jar AddOrReplaceReadGroups \\', "\n",
            "      I=${alignDir}/${sample}.${samplesuffix} \\", "\n",
            "      O=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
            "      RGID=$sample \\", "\n",
            "      RGCN=CCCB \\", "\n",
            "      RGLB=lib1 \\", "\n",
            "      RGPL=ILLUMINA \\", "\n",
            "      RGPU=NA \\", "\n",
            '      RGSM=accepted_hits.bam" >> commands.txt', "\n",
            '      sbatch --time=12:00:00 --wrap "java -jar ${EBROOTPICARD}/picard.jar AddOrReplaceReadGroups \\', "\n",
            "      I=${alignDir}/${sample}.${samplesuffix} \\", "\n",
            "      O=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
            "      RGID=$sample \\", "\n",
            "      RGCN=TheFrancisCrickInstitute \\", "\n",
            "      RGLB=lib1 \\", "\n",
            "      RGPL=ILLUMINA \\", "\n",
            "      RGPU=NA \\", "\n",
            '      RGSM=accepted_hits.bam" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.addorreplacereadgroups.slurm >> commands.txt ', "\n",
            "   done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n", "\n",
            "#################################################################################", "\n",
            "# SortSam                                                                       #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="SortSam"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'echo "SortSam co-ordinate sort" >>  commands.txt', "\n",
            'echo "SortSam output"', "\n",
            '#projectID="coordinate_sort"', "\n",
            "for sample in $samples", "\n",
            "   do", "\n",
            '      echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar SortSam \\', "\n",
            "      I=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
            "      O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
            "      SO=coordinate \\", "\n",
            '      TMP_DIR=\'pwd\'/tmp" >> commands.txt ', "\n",
            '      sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar SortSam \\', "\n",
            "      I=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
            "      O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
            "      SO=coordinate \\", "\n",
            '      TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.sortsam.slurm >> commands.txt ', "\n",
            "   done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "for sample in $samples", "\n",
            "do", "\n",
            'echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.bam" >> commands.txt  ', "\n",
            "rm ${alignDir}/${sample}.accepted_hits.readgroups.bam  ", "\n",
            "done", "\n",
            "\n",
            "#################################################################################", "\n",
            "# Reorder SAM                                                                   #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="ReorderSam"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'echo "reorder reads to match contigs in the reference" >> commands.txt', "\n",
            'echo "Reorder reads to match contigs in the reference"', "\n",
            "for sample in $samples", "\n",
            "do	", "\n",
            'echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar ReorderSam \\', "\n",
            "I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
            "O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
            "REFERENCE=${genome_fa} \\", "\n",
            'TMP_DIR=\'pwd\'/tmp" >> commands.txt ', "\n",
            "\n",
            'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar ReorderSam \\', "\n",
            "I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
            "O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
            "REFERENCE=${genome_fa} \\", "\n",
            'TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.reordersam.slurm >> commands.txt ', "\n",
            "\n",
            "done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "for sample in $samples", "\n",
            "   do", "\n",
            '      echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam" >> commands.txt', "\n",
            "      rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam", "\n",
            "   done", "\n",
            "\n",
            "#################################################################################", "\n",
            "# MarkDuplicates                                                                #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="MarkDuplicates"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'projectID="markdups"', "\n",
            'echo "mark duplicates" >> commands.txt', "\n",
            'echo "mark duplicates"', "\n",
            "   for sample in $samples", "\n",
            "      do", "\n",
            '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar MarkDuplicates \\', "\n",
            "         I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
            "         O=${alignDir}/${sample}.d.bam \\", "\n",
            "         METRICS_FILE=${alignDir}/${sample}/dup_metrics.txt \\", "\n",
            '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
            "\n",
            '         sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar MarkDuplicates \\', "\n",
            "         I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
            "         O=${alignDir}/${sample}.d.bam \\", "\n",
            "         METRICS_FILE=${alignDir}/${sample}/dup_metrics.txt \\", "\n",
            '         TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.markduplicates.slurm >> commands.txt ', "\n",
            "      done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "##############################", "\n",
            "for sample in $samples", "\n",
            "   do", "\n",
            '      echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam" >> commands.txt', "\n",
            "      rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam", "\n",
            "   done", "\n",
            "#################################################################################", "\n",
            "# Samtool indexing                                                              #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="Samtool indexing"', "\n",
            "module load SAMtools/1.3.1-foss-2016b", "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'echo "module load SAMtools/1.3.1-foss-2016b" >> commands.txt', "\n",
            'echo "Samtool Indexing "', "\n",
            "for sample in $samples", "\n",
            "   do", "\n",
            '      echo "samtools index ${alignDir}/${sample}.d.bam" >> commands.txt', "\n",
            '      sbatch --time=12:00:00 --wrap "samtools index ${alignDir}/${sample}.d.bam" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.samtools.index.slurm >> commands.txt ', "\n",
            "   done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n"
        )

        ###########################################################################
        ## Estimate library complexity                                           ##

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#################################################################################", "\n",
            "# Run Estimate Library Complexity                                               #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="EstimateLibraryComplexity"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'projectID="EstimateLibraryComplexity"', "\n",
            'echo "EstimateLibraryComplexity" >> commands.txt', "\n",
            'echo "EstimateLibraryComplexity"', "\n",
            "   for sample in $samples", "\n",
            "      do", "\n",
            '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar EstimateLibraryComplexity \\', "\n",
            "           I=${alignDir}/${sample}.d.bam \\", "\n",
            "           O=${alignDir}/${sample}.est_lib_complex_metrics.txt \\", "\n",
            '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
            "\n",
            "\n",
            'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar EstimateLibraryComplexity \\', "\n",
            "           I=${alignDir}/${sample}.d.bam \\", "\n",
            "           O=${alignDir}/${sample}.est_lib_complex_metrics.txt \\", "\n",
            '           TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.estimatelibrarycomplexity.slurm >> commands.txt ', "\n",
            "\n",
            "\n",
            "      done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "\n"
        )


        ## Done estimating library complexity                                    ##
        ###########################################################################

        ###########################################################################
        ## Add rnaseq metrics                                                    ##

        ## Add on - do existence check ##
        ## Optional steps: NULL parameterList entries are coerced to "" so the tests below work.
        refFlatFile <- obj@parameterList$refFlatFile
        if (length(refFlatFile) == 0) {
            refFlatFile <- ""
        }

        ribosomalIntervalList <- obj@parameterList$ribosomalIntervalList
        if (length(ribosomalIntervalList) == 0) {
            ribosomalIntervalList <- ""
        }

        if (refFlatFile != "" & ribosomalIntervalList != "") {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "#################################################################################", "\n",
                "# Run CollectRnaSeqMetrics                                                      #", "\n",
                "#################################################################################", "\n", "\n",
                'projectID="CollectRnaSeqMetrics"', "\n",
                'echo "###########################################################################################" >>  commands.txt', "\n",
                'projectID="CollectRnaSeqMetrics"', "\n",
                'echo "CollectRnaSeqMetrics" >> commands.txt', "\n",
                'echo "CollectRnaSeqMetrics"', "\n",
                "   for sample in $samples", "\n",
                "      do", "\n",
                '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar CollectRnaSeqMetrics \\', "\n",
                "           I=${alignDir}/${sample}.d.bam \\", "\n",
                "           O=${alignDir}/${sample}.output.RNA_Metrics \\", "\n",
                paste0("           REF_FLAT=", refFlatFile, " \\"), "\n",
                paste0("           STRAND=", strandedness, " \\"), "\n",
                paste0("           RIBOSOMAL_INTERVALS=", ribosomalIntervalList, " \\"), "\n",
                '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
                "\n",
                "\n",
                'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar CollectRnaSeqMetrics \\', "\n",
                "           I=${alignDir}/${sample}.d.bam \\", "\n",
                "           O=${alignDir}/${sample}.output.RNA_Metrics \\", "\n",
                paste0("           REF_FLAT=", refFlatFile, " \\"), "\n",
                paste0("           STRAND=", strandedness, " \\"), "\n",
                paste0("           RIBOSOMAL_INTERVALS=", ribosomalIntervalList, " \\"), "\n",
                '           TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.rnaseqmetrics.slurm >> commands.txt ', "\n",
                "\n",
                "\n",
                "      done", "\n",
                "##wait on jobs", "\n",
                "wait_on_lsf", "\n",
                "\n",
                "\n"
            )
        }
        ## End rnaseq metrics                                                    ##
        ###########################################################################

        ###########################################################################
        ## Add infer experiment                                                  ##
        bedFile <- obj@parameterList$bedFile
        if (length(bedFile) == 0) {
            bedFile <- ""
        }

        if (bedFile != "") {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "#################################################################################", "\n",
                "# Run RNASeQC Infer_experiment                                                  #", "\n",
                "#################################################################################", "\n", "\n",
                'projectID="Infer_experiment"', "\n",
                'echo "###########################################################################################" >>  commands.txt', "\n",
                'projectID="Infer_experiment"', "\n",
                'echo "Infer_experiment" >> commands.txt', "\n",
                'echo "Infer_experiment"', "\n",
                "module purge;", "\n",
                "module load RSeQC/2.6.4-foss-2016b-Python-2.7.12-R-3.3.1;", "\n",
                "   for sample in $samples", "\n",
                "      do", "\n",
                paste0(
                    'echo "infer_experiment.py -r ',
                    bedFile,
                    ' -i ${alignDir}/${sample}.d.bam > ${alignDir}/${sample}.infer_experiment.txt"  >> commands.txt \\'
                ),
                "\n",
                "\n",
                paste0(
                    'sbatch --time=12:00:00 --wrap "infer_experiment.py -r ',
                    bedFile,
                    ' -i ${alignDir}/${sample}.d.bam > ${alignDir}/${sample}.infer_experiment.txt" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.infer_experiment.slurm >> commands.txt '
                ),
                "\n",
                "      done", "\n",
                "##wait on jobs", "\n",
                "wait_on_lsf", "\n",
                "\n",
                "\n"
            )
        }
        ## End rnaseq metrics                                                    ##
        ###########################################################################

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#################################################################################", "\n",
            "# Run RNASeqC                                                                   #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="RNAseQC"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            "module load RNA-SeQC/1.1.8-Java-1.7.0_80", "\n", "\n",
            'echo "module load RNA-SeQC/1.1.8-Java-1.7.0_80" >> commands.txt', "\n",
            'echo "make RNASeqC sample list"', "\n",
            "cd ${alignDir}", "\n",
            "\n",
            "if [ ! -d ${projectID} ]; then", "\n",
            "  mkdir ${projectID}", "\n",
            "fi", "\n",
            "\n",
            "\n",
            'echo "sample list" > ${alignDir}/${projectID}/sample.list', "\n",
            "for sample in $samples", "\n",
            "do", "\n",
            'echo -e "$sample\t${alignDir}/${sample}.d.bam\tNA" >>${alignDir}/${projectID}/sample.list', "\n",
            "done", "\n",
            "#wait", "\n",
            "\n",
            'echo "run RNA-seqQC"', "\n",
            "\n",
            "#RNASeqQC requires Java version 1.7 and does not run on the most recent version. ", "\n",
            "\n",
            'echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTRNAMINSEQC}/RNA-SeQC_v1.1.8.jar \\', "\n"
        )

        ## The RNA-SeQC call is emitted twice: echoed into commands.txt, then submitted with sbatch.
        if (!obj@parameterList$paired.end) {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "-singleEnd \\", "\n"
            )
        }

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "-o ${alignDir}/${projectID}/ \\", "\n",
            "-r ${genome_fa} \\", "\n",
            "-s ${alignDir}/${projectID}/sample.list \\", "\n",
            "-t $GTFfile \\", "\n",
            "-gatkFlags '-S SILENT -U ALLOW_SEQ_DICT_INCOMPATIBILITY' \\", "\n",
            '-rRNA $rRNAfile " >> commands.txt', "\n",
            "\n",
            'sbatch --time=48:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTRNAMINSEQC}/RNA-SeQC_v1.1.8.jar \\', "\n"
        )

        if (!obj@parameterList$paired.end) {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "-singleEnd \\", "\n"
            )
        }
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "-o ${alignDir}/${projectID}/ \\", "\n",
            "-r ${genome_fa} \\", "\n",
            "-s ${alignDir}/${projectID}/sample.list \\", "\n",
            "-t $GTFfile \\", "\n",
            "-gatkFlags '-S SILENT -U ALLOW_SEQ_DICT_INCOMPATIBILITY' \\", "\n",
            '-rRNA $rRNAfile " --job-name=$project -c 1 --mem-per-cpu=7000 -o ${alignDir}/rnaseqc.slurm >> ${alignDir}/commands.txt ', "\n",
            "\n",
            "\n",
            "wait_on_lsf",
            "\n",
            "module purge; module use /camp/stp/babs/working/software/modules/all; module load multiqc/1.3-2016b-Python-2.7.12",
            "\n",
            paste0("multiqc ", obj@parameterList$workdir),
            "\n",
            "#end of file", "\n"
        )

        ## Append (not replace) to the requested character slot.
        obj <- add2vec(
            obj = obj,
            slot_name = scriptVecSlot,
            value = tempShellScriptVector
        )

        return(obj)
    }
)

## End of function                                                           ##
###############################################################################


## Done differential gene expression                                         ##
###############################################################################

###############################################################################
## Calculate Coefficient of variation                                        ##

## Assemble database table ##
# counts matrix
# DGE table
# LRT table
# RSEM counts
# Annotation

## Done calculating the coefficient of variation                             ##
###############################################################################


## Done initializing S4 object                                               ##
###############################################################################

###############################################################################
## (0a) createConcatenateFASTQfilesShellScript                               ##
#' Write a shell script that merges SRA run FASTQ files per experiment
#'
#' @description
#' For data downloaded from SRA, combines the FASTQ files of all runs (SRR)
#' belonging to one experiment (SRX) into one file per experiment. Used in the
#' "scripts" stage when public data are prepared for the house workflow (after
#' [createSRRdownloadScript()]).
#'
#' @param dfConCat A data frame with one row per run file and the columns
#'   `srrFASTQname` (input run FASTQ file name) and `srxFASTQname` (output
#'   experiment FASTQ file name). The default is a placeholder string and must
#'   be replaced.
#' @return Character vector of script lines with line breaks as separate
#'   `"\n"` elements: `"#!/bin/sh"`, then one `cat ... > <srx>` or
#'   `mv <srr> <srx>` command per unique `srxFASTQname`.
#' @details
#' * For each unique `srxFASTQname`, all matching `srrFASTQname` values are
#'   collected.
#' * More than one file: `cat file1 file2 ... > <srx>` (valid for gzip files).
#' * Exactly one file: `mv <srr> <srx>`.
#' @section Side effects:
#'   Writes `concatFASTQfiles.sh` to the current working directory via
#'   `sink()` (overwriting an existing file). The `sink()` is not protected by
#'   `on.exit()`.
#' @examples
#' \dontrun{
#' dfConCat <- data.frame(
#'     srrFASTQname = c("SRR001_1.fastq.gz", "SRR002_1.fastq.gz"),
#'     srxFASTQname = c("SRX01_R1.fastq.gz", "SRX01_R1.fastq.gz")
#' )
#' scriptVec <- createConcatenateFASTQfilesShellScript(dfConCat = dfConCat)
#' }
#' @seealso [createSRRdownloadScript()], [createSRAdownloadScript()]
#' @family pipeline scripts functions
#' @export
createConcatenateFASTQfilesShellScript <- function(
  dfConCat = "dataframe with SRR inut and SRX output file names"
) {
    ## Determine need to concatenate ##
    ## NB: srxVec and srrVec are computed but never used below.
    srxVec <- as.vector(unique(dfConCat$srxFASTQname))
    srrVec <- as.vector(unique(dfConCat$srrFASTQname))

    SRXvec <- as.vector(
        unique(
            dfConCat$srxFASTQname
        )
    )

    ## Create shell script ##


    scriptVec <- as.vector(NULL, mode = "character")
    scriptVec <- c(
        scriptVec,
        "#!/bin/sh",
        "\n"
    )


    for (i in 1:length(SRXvec)) {
        catFiles <- as.vector(
            dfConCat[dfConCat$srxFASTQname == SRXvec[i], "srrFASTQname"]
        )


        ## Several runs per experiment -> concatenate (valid for gzip); a single run -> rename.
        if (length(catFiles) > 1) {
            catCMD <- paste0(
                "cat ",
                paste(catFiles, collapse = " "),
                " > ",
                SRXvec[i]
            )
        } else {
            catCMD <- paste0(
                "mv ",
                catFiles[1],
                " ",
                SRXvec[i]
            )
        }

        scriptVec <- c(
            scriptVec,
            catCMD,
            "\n"
        )
    }

    ## Written to the current working directory; sink() is not protected by on.exit().
    sink("concatFASTQfiles.sh")
    for (i in 1:length(scriptVec)) {
        cat(scriptVec[i])
    }

    sink()

    return(scriptVec)
}

## End (0d)                                                                  ##
###############################################################################


###############################################################################
## (00) hpcClusterSubmisison                                                 ##
#' Build an sbatch command line for a single shell command
#'
#' @description
#' Wraps a shell command into a Slurm `sbatch --wrap` call string. Helper for
#' the "scripts" stage of the house workflow. The function name contains a
#' historical typo ("Submisison") and is kept for compatibility; see also the
#' unrelated empty generic [hpcClusterSubmission()].
#'
#' @param CMDstring Character(1), default `"ls"`. Command to run; it is placed
#'   inside double quotes, so it must not contain unescaped double quotes.
#' @param jobname Character(1), default `"SBhpcRun"`. Slurm `--job-name`.
#' @param cores Numeric(1), default `1`. Value for `-c` (CPUs per task).
#' @param memPerCpu Numeric(1), default `7000`. Value for `--mem-per-cpu` (MB).
#' @param logFN Character(1), default `"report.file.slurm"`. Slurm output file
#'   (`-o`).
#' @param commands.text.file Character(1), default `"commands.txt"`. File the
#'   sbatch output (job id message) is appended to with `>>`.
#' @return Character(1):
#'   `sbatch --time=12:00:00 --wrap "<CMDstring>" --job-name=<jobname> -c <cores> --mem-per-cpu=<memPerCpu> -o <logFN> >> <commands.text.file>`.
#' @details The pieces are pasted without separators; the wall time is fixed
#'   at 12 hours. The command is not submitted.
#' @section Side effects:
#'   None.
#' @examples
#' hpcClusterSubmisison(
#'     CMDstring = "samtools index sample1.bam",
#'     jobname = "p123",
#'     cores = 1,
#'     memPerCpu = 7000,
#'     logFN = "logs/sample1.index.slurm"
#' )
#' @seealso [createTrimGaloreShellScript()], [createAlignmentShellScript()]
#' @family pipeline scripts functions
#' @export
hpcClusterSubmisison <- function(
  CMDstring = "ls",
  jobname = "SBhpcRun",
  cores = 1,
  memPerCpu = 7000,
  logFN = "report.file.slurm",
  commands.text.file = "commands.txt"
) {
    ## CMDstring is wrapped in double quotes; embedded double quotes are not escaped.
    hpcString <- c(
        'sbatch --time=12:00:00 --wrap "',
        CMDstring,
        '" --job-name=',
        jobname,
        " -c ",
        cores,
        " --mem-per-cpu=",
        memPerCpu,
        " -o ",
        logFN,
        " >> ",
        commands.text.file
    )

    hpcString <- paste(hpcString, collapse = "")
    return(hpcString)
}

## Done cluster submission                                                   ##
###############################################################################

#' Placeholder generic for HPC cluster submission (no implementation)
#'
#' @description
#' Empty S4 generic: its `def` has an empty body, no methods are defined in
#' the package, and it is not exported. It is unrelated to the working helper
#' [hpcClusterSubmisison()] (note the spelling).
#'
#' @param obj Any object; ignored.
#' @return `NULL`.
#' @details Kept only because it is part of the package namespace.
#' @section Side effects:
#'   None.
#' @examples
#' \dontrun{
#' biologicSeqTools2:::hpcClusterSubmission(Obio) # returns NULL
#' }
#' @seealso [hpcClusterSubmisison()]
#' @family pipeline scripts functions
#' @keywords internal
setGeneric(
    name = "hpcClusterSubmission",
    def = function(obj) {}
)


###############################################################################
# (4) create.trim.galore.shell.script                                         #
###############################################################################
#' Append a Trim Galore adapter/quality-trimming script to a bioLOGIC object
#'
#' @description
#' Builds the bash/Slurm script that runs Trim Galore on the FASTQ files of
#' every sample and renames the outputs to `<sample.id>_trimgalore_R1/R2.fastq.gz`.
#' First of the sub-scripts assembled by [createbulkRNASeqAnalysisBashScripts()]
#' in the "scripts" stage of the bulk RNA-seq house workflow. The script is only
#' stored in the object; nothing is executed or written.
#'
#' @param obj A `bioLOGIC` object with `dfDesign$sample.id` and the
#'   `parameterList` entries listed in Details. No default.
#' @param scriptVecSlot Character(1), default `"scriptVec"`. Name of the
#'   character slot the script lines are appended to.
#' @return The modified `bioLOGIC` object:
#'   * slot `scriptVecSlot`: script appended (line breaks as separate `"\n"`
#'     elements);
#'   * `dfDesign$FASTQ`: copy of `sample.id`;
#'   * `dfDesign$FASTQ_trimgalore`: `paste0(sample.id, "_trimgalore")`.
#' @details
#' Required `obj@parameterList` entries: `workdir` (log directory is
#' `gsub("workdir", "logs", workdir)` and must end with `/`), `project_id`,
#' `paired.end`, `fastqDir` (ending with `/`), `TrimGaloreMinQuality`,
#' `TrimGaloreMinLength`, `ModuleTrimGalore`.
#' * Defines the bash function `wait_on_lsf` (polls `squeue --name=$project`
#'   every 300 s) and `project=<project_id>`; later sub-scripts rely on these.
#' * Per unique `sample.id`: `trim_galore -q <q> [--paired] --length <l> -o <fastqDir>`
#'   on `<fastqDir><sample.id>_R1.fastq.gz` (and `_R2` if paired-end),
#'   submitted with `sbatch` (12 h, 1 core, 7000 MB) and echoed to `commands.txt`.
#'   Adapters are auto-detected.
#' * After all jobs finish, Trim Galore outputs (`_R1_val_1.fq.gz`,
#'   `_R2_val_2.fq.gz` or `_R1_trimmed.fq.gz`) are renamed with `mv`.
#' @section Side effects:
#'   None in R. The generated script creates the log directory, appends to
#'   `commands.txt` and renames FASTQ files in `fastqDir`.
#' @examples
#' \dontrun{
#' Obio <- createTrimGaloreShellScript(obj = Obio)
#' }
#' @seealso [createbulkRNASeqAnalysisBashScripts()], [createAlignmentShellScript()],
#'   [add2vec()]
#' @family pipeline scripts functions
#' @export
setGeneric(
    name = "createTrimGaloreShellScript",
    def = function(obj,
                   scriptVecSlot = "scriptVec") {
        tempShellScriptVector <- as.vector(NULL, mode = "character")
        ## Parameters ##
        ## One trim_galore job per unique sample.id; FASTQ files are expected as
        ## <fastqDir><sample.id>_R1.fastq.gz (and _R2 for paired-end).
        FASTQ <- unique(obj@dfDesign$sample.id)
        obj@dfDesign$FASTQ <- obj@dfDesign$sample.id

        ## Log directory is derived from workdir by text substitution and must end with '/'.
        logdir <- gsub("workdir", "logs", obj@parameterList$workdir)

        ## Create core script ##
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#!/bin/sh",
            "\n",
            "###############################################################################",
            "\n",
            "## Adapter- and Quality triming using trimgalore                             ##",
            "\n",
            "## Parameters:                                                               ##",
            "\n",
            paste0("## Minimum read length: ", obj@parameterList$TrimGaloreMinLength, "bp"),
            "\n",
            paste0("## Quality score cut-off: ", obj@parameterList$TrimGaloreMinQuality),
            "\n",
            "\n",
            paste0("if [ ! -d ", logdir, " ]; then"),
            "\n",
            paste0("  mkdir ", logdir),
            "\n",
            "fi",
            "\n",
            "\n",
            paste0(
                "project=",
                obj@parameterList$project_id
            ),
            "\n",
            "\n",
            "#################################################################################",
            "\n",
            "##FUNCTIONS######################################################################",
            "\n",
            "#################################################################################",
            "\n",
            "\n",
            "wait_on_lsf() { ## wait on jobs{",
            "\n",
            "sleep 300",
            "\n",
            "n=`squeue --name=$project  | wc -l`",
            "\n",
            # cat('n=n-1');  cat('\n');
            "while [ $n -ne 1 ]",
            "\n",
            "do",
            "\n",
            "n=`squeue --name=$project  | wc -l`",
            "\n",
            # cat('n=n-1');  cat('\n');
            "((z=$n-1))",
            "\n",
            "#number of running",
            "\n",
            "echo \"$project jobs running: $z\"",
            "\n",
            "#number of pending",
            "\n",
            "sleep 300",
            "\n",
            "done",
            "\n",
            "}",
            "\n",
            "\n",
            "\n",
            "\n",
            paste0("module load ", obj@parameterList$ModuleTrimGalore),
            "\n",
            "\n"
        )

        ## Removing this -a AGATCGGAAGAGC  should enable outodetection of adaptor

        if (obj@parameterList$paired.end) {
            cmd.part1 <- paste0("trim_galore -q ", obj@parameterList$TrimGaloreMinQuality, " --paired --length ", obj@parameterList$TrimGaloreMinLength, " -o ", obj@parameterList$fastqDir, " ")
            for (i in 1:length(FASTQ)) {
                r1 <- paste0(obj@parameterList$fastqDir, FASTQ[i], "_R1.fastq.gz")
                r2 <- paste0(obj@parameterList$fastqDir, FASTQ[i], "_R2.fastq.gz")

                cmd <- paste0(cmd.part1, r1, " ", r2)
                cmd1 <- paste0(
                    "sbatch --time=12:00:00 --wrap '",
                    cmd,
                    "' --job-name=",
                    obj@parameterList$project_id,
                    " -c 1 --mem-per-cpu=7000 -o ",
                    logdir,
                    FASTQ[i],
                    ".cutadapt.slurm >> commands.txt"
                )

                cmd2 <- paste0(
                    "echo '",
                    cmd,
                    "' >> commands.txt"
                )

                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    "## Running in paired-end mode",
                    "\n",
                    cmd1,
                    "\n",
                    cmd2,
                    "\n",
                    "echo '###################################################' >> commands.txt",
                    "\n",
                    "\n"
                )
            }
        } else {
            cmd.part1 <- paste0("trim_galore -q ", obj@parameterList$TrimGaloreMinQuality, " --length ", obj@parameterList$TrimGaloreMinLength, " -o ", obj@parameterList$fastqDir, " ")
            for (i in 1:length(FASTQ)) {
                r1 <- paste0(
                    obj@parameterList$fastqDir,
                    FASTQ[i],
                    "_R1.fastq.gz"
                )

                cmd <- paste0(
                    cmd.part1,
                    r1
                )

                cmd1 <- paste0(
                    "sbatch --time=12:00:00 --wrap '",
                    cmd,
                    "' --job-name=",
                    obj@parameterList$project_id,
                    " -c 1 --mem-per-cpu=7000 -o ",
                    logdir,
                    FASTQ[i],
                    ".cutadapt.slurm >> commands.txt"
                )

                cmd2 <- paste0(
                    "echo '",
                    cmd,
                    "' >> commands.txt"
                )

                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    "## Running in single-end mode",
                    "\n",
                    cmd1,
                    "\n",
                    cmd2,
                    "\n",
                    "\n",
                    "echo '###################################################' >> commands.txt",
                    "\n",
                    "\n"
                )
            }
        }


        ## Wait until all files are done ##
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "wait_on_lsf",
            "\n",
            "\n"
        )

        ## Rename output files ##
        ## After all jobs finish, rename trim_galore outputs (_val_1/_val_2 or _trimmed)
        ## to <sample.id>_trimgalore_R1/R2.fastq.gz, matching FASTQ_trimgalore below.
        for (i in 1:length(FASTQ)) {
            if (obj@parameterList$paired.end) {
                r1 <- paste0(obj@parameterList$fastqDir, FASTQ[i], "_trimgalore_R1.fastq.gz")
                r2 <- paste0(obj@parameterList$fastqDir, FASTQ[i], "_trimgalore_R2.fastq.gz")
                tg.r1 <- gsub(
                    "_R1.fastq.gz",
                    "_R1_val_1.fq.gz",
                    paste0(
                        obj@parameterList$fastqDir,
                        FASTQ[i],
                        "_R1.fastq.gz"
                    )
                )

                tg.r2 <- gsub(
                    "_R2.fastq.gz",
                    "_R2_val_2.fq.gz",
                    paste0(
                        obj@parameterList$fastqDir,
                        FASTQ[i],
                        "_R2.fastq.gz"
                    )
                )

                cmd1 <- paste0(
                    "mv ",
                    tg.r1,
                    " ",
                    r1
                )

                cmd2 <- paste0(
                    "mv ",
                    tg.r2,
                    " ",
                    r2
                )

                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    cmd1,
                    "\n",
                    cmd2,
                    "\n"
                )
            } else {
                r1 <- paste0(
                    obj@parameterList$fastqDir,
                    FASTQ[i],
                    "_trimgalore_R1.fastq.gz"
                )

                tg.r1 <- gsub(
                    "_R1.fastq.gz",
                    "_R1_trimmed.fq.gz",
                    paste0(
                        obj@parameterList$fastqDir,
                        FASTQ[i],
                        "_R1.fastq.gz"
                    )
                )

                cmd1 <- paste0(
                    "mv ",
                    tg.r1,
                    " ",
                    r1
                )
                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    cmd1,
                    "\n"
                )
            }

            tempShellScriptVector <- c(
                tempShellScriptVector,
                "echo '###################################################' >> commands.txt",
                "\n",
                "###############################################################################",
                "\n"
            )
        }

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "\n",
            "\n",
            "wait_on_lsf",
            "\n",
            "\n",
            "## End of adaptor- and quality triming script                                ##",
            "\n",
            "###############################################################################",
            "\n",
            "\n",
            "\n",
            "\n"
        )

        ## Write shell script to file ##
        # setwd(localWorkDir)

        # sink(paste0(project.code, ".trimgalore.script.sh"))

        # for (i in 1:length(tempShellScriptVector)){
        #    cat(tempShellScriptVector[i])
        # }

        # sink()
        # If created on a windows machine, don't forget to
        # tr -d '\r' <X.cutadapt.script.sh> conv.x.cutadapt.script.sh

        ## Edit 20180305 ##
        # df.design[["FASTQ_trimgalore"]] = paste0(df.design$FASTQ, "_trimgalore")
        obj@dfDesign[["FASTQ_trimgalore"]] <- paste0(obj@dfDesign$sample.id, "_trimgalore")

        ## NB: result.list is built but never used (legacy return value).
        result.list <- list(
            "obj" = obj,
            "ShellScriptVector" = tempShellScriptVector
        )
        # return(result.list)
        obj <- add2vec(
            obj = obj,
            slot_name = scriptVecSlot,
            value = tempShellScriptVector
        )

        return(obj)
    }
)


## End of function                                                           ##
###############################################################################


###############################################################################
# (6)create.alignment.shell.script                                            #
###############################################################################
#' Append a FastQC and RSEM-STAR alignment script to a bioLOGIC object
#'
#' @description
#' Builds the bash/Slurm script that runs FastQC and `rsem-calculate-expression
#' --star` for every sample and finally `rsem-generate-data-matrix` to create
#' the gene count matrix. Second sub-script assembled by
#' [createbulkRNASeqAnalysisBashScripts()] in the "scripts" stage of the bulk
#' RNA-seq house workflow.
#'
#' @param obj A `bioLOGIC` object with `dfDesign` and the `parameterList`
#'   entries listed in Details. No default.
#' @param scriptVecSlot Character(1), default `"scriptVec"`. Name of the
#'   character slot the script lines are appended to.
#' @return The modified `bioLOGIC` object:
#'   * slot `scriptVecSlot`: script appended (line breaks as separate `"\n"`
#'     elements);
#'   * `parameterList$forward_prob`: `"--forward-prob 0.0"` if `stranded`,
#'     otherwise `"--forward-prob 0.5"`;
#'   * `parameterList$RSEMcountDataFile`: `paste0(project_id, ".count.data.txt")`.
#' @details
#' Required `obj@parameterList` entries: `stranded`, `paired.end`, `workdir`,
#' `localWorkDir`, `AlignFASTQcolumn` (column of `dfDesign` holding FASTQ base
#' names, e.g. `"FASTQ_trimgalore"`), `logDir`, `FASTQCdir`,
#' `AlignOutputEnsDir`, `AlignSampleDir`, `fastqDir`, `genomeIndex`,
#' `project_id`, `ModuleFASTQC`; `AlignForwardProb` is optional (prefixed to
#' the input file arguments).
#' * The unique values of `dfDesign[, AlignFASTQcolumn]` and
#'   `dfDesign$sample.id` are matched by position.
#' * Per sample: FastQC (8 threads) on `<fastqDir><FASTQ>_R1.fastq.gz`
#'   (paired-end: only the R1 command is emitted) and
#'   `rsem-calculate-expression --star --num-threads 6 --calc-ci --ci-memory 10240 --estimate-rspd --seed 1 --star-output-genome-bam --star-gzipped-read-file <forward_prob>`
#'   writing to `<AlignOutputEnsDir><sample.id>`; jobs via `sbatch`
#'   (FastQC 1 core, RSEM 12 cores, 7000 MB per core, 12 h).
#' * Then `wait_on_lsf` (defined by [createTrimGaloreShellScript()]) and
#'   `rsem-generate-data-matrix <workdir>RSEM/Ensembl/<sample>.genes.results ... > ./RSEM/<project_id>.count.data.txt`.
#' * Environment modules are hard-coded (Perl 5.24.0, RSEM 1.3.0, STAR 2.5.2a
#'   for alignment; RSEM 1.2.31 for the matrix step).
#' @section Side effects:
#'   Changes the R working directory to `parameterList$localWorkDir` with
#'   `setwd()` and does not restore it. No files written. The generated script
#'   creates the RSEM, log, FastQC and per-sample directories and appends to
#'   `commands.txt`.
#' @note For paired-end data the FastQC command for R2 is built but never
#'   added to the script. The generated script calls `wait_on_lsf`, which is
#'   only defined if the trim galore script precedes it.
#' @examples
#' \dontrun{
#' Obio <- createAlignmentShellScript(obj = Obio)
#' }
#' @seealso [createTrimGaloreShellScript()], [createRNAseqQCscript()],
#'   [createbulkRNASeqAnalysisBashScripts()], [add2vec()]
#' @family pipeline scripts functions
#' @export
setGeneric(
    name = "createAlignmentShellScript",
    def = function(obj,
                   scriptVecSlot = "scriptVec") {
        ###############################################################################
        # Create shell script for FASTQC and RSEM                                      #
        ###############################################################################
        # FASTCQ commands and parameters
        # load.fastqc.module   <- "module load FastQC/0.11.5-Java-1.8.0_92"
        fastqc.exe <- "fastqc"
        FASTQC_option1 <- "--threads 8 "

        ## RSEM --forward-prob 0.0 = reverse-stranded (e.g. dUTP) libraries, 0.5 = unstranded.
        if (obj@parameterList$stranded) {
            obj@parameterList$forward_prob <- "--forward-prob 0.0"
        } else {
            obj@parameterList$forward_prob <- "--forward-prob 0.5"
        }

        tempShellScriptVector <- as.vector(NULL, mode = "character")

        RSEMdir <- paste(
            obj@parameterList$workdir,
            "RSEM",
            sep = ""
        )


        # Alignment to ensemble to pick up non-coding RNAs
        # refSeq.index = "/farm/home/patel35/GENOME/hg19/index/RSEM/refseq/19-02-15/hg19"
        ## FASTQ and sample.id are paired by position: both must have the same number
        ## of unique values in the same order.
        FASTQ <- unique(obj@dfDesign[, obj@parameterList$AlignFASTQcolumn])
        sample.id <- unique(obj@dfDesign$sample.id)


        # Create design file
        # Start making a shell script that dispatches all samples for FASTQC and RSEM alignment
        ## Changes the R session working directory and does not restore it.
        setwd(obj@parameterList$localWorkDir)

        ## Begin creation of shell script vector ##
        tempShellScriptVector <- c(
            "#!/bin/sh",
            "\n",
            "\n",
            "###############################################################################",
            "\n",
            "## STAR Alignment to reference transcriptome                                 ##",
            "\n",
            "\n",
            "###############################################################################",
            "\n",
            "# Create required folders                                                     #",
            "\n",
            "###############################################################################",
            "\n",
            "\n",
            paste0("if [ ! -d ", RSEMdir, " ]; then"),
            "\n",
            paste0("    mkdir -p ", RSEMdir),
            "\n",
            "fi",
            "\n",
            "\n",
            paste0("if [ ! -d ", obj@parameterList$logDir, " ]; then"),
            "\n",
            paste0("    mkdir -p ", obj@parameterList$logDir),
            "\n",
            "fi",
            "\n",
            "\n",
            paste0("if [ ! -d ", obj@parameterList$FASTQCdir, " ]; then"),
            "\n",
            paste0("    mkdir -p ", obj@parameterList$FASTQCdir),
            "\n",
            "fi",
            "\n",
            "\n",
            paste0("if [ ! -d ", obj@parameterList$AlignOutputEnsDir, " ]; then"),
            "\n",
            paste0("    mkdir -p ", obj@parameterList$AlignOutputEnsDir),
            "\n",
            "fi",
            "\n",
            "\n",
            "\n"
        )

        if (obj@parameterList$paired.end) {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "## Mode: Paired-end",
                "\n",
                "\n"
            )
        } else {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "## Mode: Single-end",
                "\n",
                "\n"
            )
        }

        for (i in 1:length(FASTQ)) {
            sample.label <- sample.id[i]
            ## QC using FASTQC
            if (obj@parameterList$paired.end) {
                FQ.R1 <- paste(FASTQ[i], "_R1.fastq.gz", sep = "")
                FQ.R2 <- paste(FASTQ[i], "_R2.fastq.gz", sep = "")
                FASTQC.CMD.R1 <- paste(
                    fastqc.exe,
                    " --outdir ",
                    obj@parameterList$FASTQCdir, " ",
                    FASTQC_option1,
                    obj@parameterList$fastqDir,
                    FQ.R1,
                    sep = ""
                )

                FASTQC.CMD.R2 <- paste(
                    fastqc.exe,
                    " --outdir ",
                    obj@parameterList$FASTQCdir, " ",
                    FASTQC_option1,
                    obj@parameterList$fastqDir,
                    FQ.R2,
                    sep = ""
                )

                FASTQC.CMD.R1 <- paste(
                    'sbatch --time=12:00:00 --wrap "',
                    FASTQC.CMD.R1,
                    '" --job-name=',
                    obj@parameterList$project_id,
                    " -c 1 --mem-per-cpu=7000 -o ",
                    obj@parameterList$logDir,
                    "/",
                    FASTQ[i],
                    "_R1.fastqc.slurm >> commands.txt",
                    sep = ""
                )

                FASTQC.CMD.R2 <- paste(
                    'sbatch --time=12:00:00 --wrap "',
                    FASTQC.CMD.R2,
                    '" --job-name=',
                    obj@parameterList$project_id,
                    " -c 1 --mem-per-cpu=7000 -o ",
                    obj@parameterList$logDir, "/", FASTQ[i], "_R2.fastqc.slurm >> commands.txt",
                    sep = ""
                )
            } else {
                FQ.R <- paste(FASTQ[i], "_R1.fastq.gz", sep = "")
                FASTQC.CMD.R <- paste(
                    fastqc.exe,
                    " --outdir ",
                    obj@parameterList$FASTQCdir,
                    " ",
                    FASTQC_option1,
                    obj@parameterList$fastqDir,
                    FQ.R,
                    sep = ""
                )

                FASTQC.CMD.R <- paste(
                    'sbatch --time=12:00:00 --wrap "',
                    FASTQC.CMD.R,
                    '" --job-name=',
                    obj@parameterList$project_id,
                    " -c 1 --mem-per-cpu=7000 -o ",
                    obj@parameterList$logDir,
                    sample.id[i],
                    ".fastqc.slurm >> commands.txt",
                    sep = ""
                )
            }


            ## Prepare RSEM command ##
            ## Build RSEM base command ##
            temp <- paste(
                "--temporary-folder ",
                obj@parameterList$workdir,
                "RSEM/Ensembl/",
                sep = ""
            )

            temp.folder <- paste(
                temp,
                sample.label,
                "/temp/",
                sep = ""
            )

            RSEM.exe <- paste0(
                "rsem-calculate-expression ",
                temp.folder, " ",
                "--star ",
                "--num-threads 6 ",
                "--calc-ci", " ",
                "--ci-memory 10240 ",
                "--estimate-rspd ",
                "--seed 1 ",
                "--star-output-genome-bam ",
                "--star-gzipped-read-file ",
                obj@parameterList$forward_prob
            )

            mkdir <- paste(
                obj@parameterList$AlignSampleDir,
                "/", sample.label,
                sep = ""
            )


            if (obj@parameterList$paired.end) {
                input.fastq.files <- paste0(
                    obj@parameterList$AlignForwardProb, " ",
                    "--paired-end ", obj@parameterList$fastqDir, FQ.R1, " ", obj@parameterList$fastqDir, FQ.R2, " "
                )
            } else {
                input.fastq.files <- paste0(
                    obj@parameterList$AlignForwardProb, " ",
                    obj@parameterList$fastqDir, FQ.R, " "
                )
            }


            RSEM.CMD <- paste(
                RSEM.exe,
                input.fastq.files,
                obj@parameterList$genomeIndex, " ",
                obj@parameterList$AlignOutputEnsDir, sample.label, " > ", obj@parameterList$logDir,
                sample.label, ".log", " ", "2>&1",
                sep = ""
            )


            RSEM.CMD <- paste(
                'sbatch --time=12:00:00 --wrap "',
                RSEM.CMD,
                '" --job-name=',
                obj@parameterList$project_id,
                " -c 12 --mem-per-cpu=7000 -o ",
                obj@parameterList$logDir,
                sample.id[i],
                ".RSEM.slurm >> commands.txt",
                sep = ""
            )

            tempShellScriptVector <- c(
                tempShellScriptVector,
                "###############################################################################",
                "\n",
                paste(
                    "# Start",
                    sample.id[i],
                    "-submission                                                  #",
                    sep = ""
                ),
                "\n",
                "###############################################################################",
                "\n",
                "\n",
                paste0("if [ ! -d ", mkdir, " ]; then"),
                "\n",
                paste0("    mkdir -p ", mkdir),
                "\n",
                "fi",
                "\n",
                "\n",
                "\n",
                "## FASTQC ##",
                "\n",
                obj@parameterList$ModuleFASTQC,
                "\n",
                "\n"
            )


            ## NB: only the R1 FASTQC command is added for paired-end data; FASTQC.CMD.R2 is unused.
            if (obj@parameterList$paired.end) {
                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    FASTQC.CMD.R1,
                    "\n"
                )
            } else {
                tempShellScriptVector <- c(
                    tempShellScriptVector,
                    FASTQC.CMD.R,
                    "\n"
                )
            }

            tempShellScriptVector <- c(
                tempShellScriptVector,
                "\n",
                "## RSEM-STAR ##",
                "\n",
                "module load Perl/5.24.0-foss-2016b",
                "\n",
                "module load RSEM/1.3.0-foss-2016b",
                "\n",
                "module load STAR/2.5.2a-foss-2016b",
                "\n",
                "\n",
                # cat('module load Bowtie2/2.2.9-foss-2016b'); cat('\n');cat('\n');
                RSEM.CMD,
                "\n",
                "\n"
            )
        } # End of shell script loop for one sample

        ## wait_on_lsf is defined by the trim galore script that precedes this one in scriptVec.
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "## End of FASTQC and alignment script                                        ##",
            "\n",
            "###############################################################################",
            "\n",
            "\n",
            "\n",
            "\n",
            "##wait on jobs",
            "\n",
            "wait_on_lsf",
            "\n",
            "# Feature to be activated",
            "\n",
            "module load RSEM/1.2.31-foss-2016b",
            "\n"
        )

        ## Create RSEM part ##
        ## Gene-level count matrix from all RSEM .genes.results files.
        obj@parameterList$RSEMcountDataFile <- paste0(
            obj@parameterList$project_id,
            ".count.data.txt"
        )

        samples <- as.vector(
            unique(
                obj@dfDesign$sample.id
            )
        )

        files <- paste(
            obj@parameterList$workdir,
            "RSEM/Ensembl/",
            samples,
            ".genes.results",
            sep = ""
        )

        files <- paste(
            files,
            collapse = " "
        )

        RSEM.CMD <- paste(
            "rsem-generate-data-matrix ",
            files,
            " > ./RSEM/",
            obj@parameterList$RSEMcountDataFile,
            sep = ""
        )

        tempShellScriptVector <- c(
            tempShellScriptVector,
            "## RSEM Create data matrix ##",
            "\n",
            RSEM.CMD,
            "\n"
        )

        ## Done creating shell script line vector ##

        # sink(
        #    paste0(
        #        project.code,
        #        ".create.fastq.and.rsem.cmds.for.all.samples.sh"
        #    )
        # )

        # for (i in 1:length(tempShellScriptVector)){
        #    cat(tempShellScriptVector[i])
        # }


        # sink();
        # returnList <- list(
        #    "obj" = obj,
        #    "shellScriptVector" = tempShellScriptVector
        # )

        obj <- add2vec(
            obj = obj,
            slot_name = scriptVecSlot,
            value = tempShellScriptVector
        )

        return(obj)
    }
)
## End of function ############################################################
###############################################################################

###############################################################################
# (5) create.rnaseqc.script                                                   #
###############################################################################
#' Write a standalone Picard / RSeQC / RNA-SeQC quality-control script
#'
#' @description
#' Legacy, argument-driven version of [createRNAseqQCscript()]: builds the same
#' BAM post-processing and QC script from explicit arguments instead of a
#' `bioLOGIC` object and writes it to a file. "Scripts" stage of the house
#' workflow; superseded by [createRNAseqQCscript()].
#'
#' @param df.design Data frame with one row per sample. No default.
#' @param sample.column Character(1), default `"sample.id"`. Column of
#'   `df.design` holding the sample names (BAM file prefixes).
#' @param project.code Character(1), default `"p103"`. Prefix of the output
#'   file name.
#' @param project Character(1), default `"SB_RNAseqQC"`. Slurm job name
#'   (`$project` in the script).
#' @param basedataDir Character(1). Directory with the BAM files; the default
#'   is a hard-coded `/camp/` path of an old project and must be replaced.
#' @param bam.suffix Character(1), default `"STAR.genome.bam"`. BAM suffix;
#'   files are `<basedataDir>/<sample>.<bam.suffix>`.
#' @param GTFfile Character(1). RNA-SeQC GTF file; default is a hard-coded
#'   `/camp/` GRCh38 release-86 path that must be replaced.
#' @param rRNAfile Character(1). RNA-SeQC rRNA interval list; default is a
#'   hard-coded `/camp/` GRCh38 path that must be replaced.
#' @param genome.fa Character(1). Genome FASTA; default is a hard-coded
#'   `/camp/` GRCh38 path that must be replaced.
#' @param refFlatFile Character(1), default `""`. Picard refFlat file;
#'   CollectRnaSeqMetrics is only added if this and `ribosomalIntervalList`
#'   are both non-empty.
#' @param ribosomalIntervalList Character(1), default `""`. Picard ribosomal
#'   interval list.
#' @param bedFile Character(1), default `""`. Gene-model BED file; RSeQC
#'   `infer_experiment.py` is only added if non-empty.
#' @param paired.end Logical(1), default `FALSE`. If `FALSE`, `-singleEnd` is
#'   passed to RNA-SeQC.
#' @param strandSpecific Logical(1), default `TRUE`. Picard `STRAND` is
#'   `SECOND_READ_TRANSCRIPTION_STRAND` if `TRUE`, else `NONE`.
#' @return Character vector of script lines (line breaks as separate `"\n"`
#'   elements).
#' @details
#' Same steps as [createRNAseqQCscript()] (read groups, sort, reorder, mark
#' duplicates, index, optional CollectRnaSeqMetrics, EstimateLibraryComplexity,
#' optional infer_experiment, RNA-SeQC, MultiQC) with two differences:
#' CollectRnaSeqMetrics precedes EstimateLibraryComplexity, and RNA-SeQC gets a
#' 12 h instead of a 48 h limit.
#' @section Side effects:
#'   Writes `<project.code>.rnaseqc.script.sh` to the current working directory
#'   via `sink()` (not protected by `on.exit()`). Reads the global variable
#'   `workdir` (used for the `multiqc` line).
#' @note Not exported. Errors with "object 'workdir' not found" unless a
#'   variable `workdir` exists in the global environment.
#' @examples
#' \dontrun{
#' workdir <- "/path/to/project/workdir/"
#' scriptVec <- biologicSeqTools2:::create.rnaseqc.script(
#'     df.design = dfDesign,
#'     project.code = "p123",
#'     project = "p123_QC",
#'     basedataDir = "/path/to/project/workdir/RSEM/Ensembl",
#'     GTFfile = "/path/to/genes.rnaseqc.gtf",
#'     rRNAfile = "/path/to/rRNA.list",
#'     genome.fa = "/path/to/genome.fa",
#'     paired.end = TRUE
#' )
#' }
#' @seealso [createRNAseqQCscript()]
#' @family pipeline scripts functions
#' @keywords internal
create.rnaseqc.script <- function(
  df.design,
  sample.column = "sample.id",
  project.code = "p103",
  project = "SB_RNAseqQC",
  basedataDir = "/camp/stp/babs/working/boeings/Projects/103_VTL_ES_RNA_seq_BAFF_timecourse_hs/workdir/RSEM/Ensembl",
  bam.suffix = "STAR.genome.bam",
  GTFfile = "/camp/stp/babs/working/data/genomes/homo_sapiens/ensembl/GRCh38/release-86/gtf/Homo_sapiens.GRCh38.86.rnaseqc.gtf",
  rRNAfile = "/camp/stp/babs/working/data/genomes/homo_sapiens/ensembl/GRCh38/release-86/gtf/Homo_sapiens.GRCh38.86.rRNA.list",
  genome.fa = "/camp/stp/babs/working/data/genomes/homo_sapiens/ensembl/GRCh38/release-86/genome/Homo_sapiens.GRCh38.dna_sm.primary_assembly.fa",
  refFlatFile = "",
  ribosomalIntervalList = "",
  bedFile = "",
  paired.end = FALSE,
  strandSpecific = TRUE
) {
    tempShellScriptVector <- as.vector(NULL, mode = "character")

    if (strandSpecific) {
        strandedness <- "SECOND_READ_TRANSCRIPTION_STRAND"
    } else {
        strandedness <- "NONE"
    }
    ## Order samples so that sortin is > condition > sample.group > sample.id
    # df.design <- df.design[order(df.design$dataseries, df.design$sample.group, df.design$sample.id),]

    samples <- as.vector(
        unique(
            df.design[, sample.column]
        )
    )

    tempShellScriptVector <- c(
        tempShellScriptVector,
        "#!/bin/sh",
        "\n",
        "#Copy this shell script into the project directory and run it from there.",
        "\n",
        "#################################################################################",
        "\n",
        "##Create log directory ##########################################################",
        "\n",
        "if [ ! -d logs ]; then",
        "\n",
        "  mkdir logs",
        "\n",
        "fi",
        "\n",
        "\n",
        "#################################################################################",
        "\n",
        "###VARIABLES#####################################################################",
        "\n",
        "#################################################################################",
        "\n",
        paste0('project="', project, '"'),
        "\n",
        'projectID=""',
        "\n",
        "#Path to the directory with the BAM files", "\n",
        "#FASTQ files have to be named [sample_name_as_given_in_samples_below]_R1.fastq.gz or [sample_name_as_given_in_samples_below]_R2.fastq.gz", "\n",
        paste0('alignDir="', basedataDir, '"'), "\n",
        paste0('GTFfile="', GTFfile, '"'), "\n",
        # paste0('GTFfile_RNASeQC="', GTFfile.RNASeQC, '"'), '\n',
        paste0('rRNAfile="', rRNAfile, '"'),
        "\n",
        "\n",
        paste0('samplesuffix="', bam.suffix, '"'),
        "\n",
        "\n",
        paste0('genome_fa="', genome.fa, '"'), "\n"
    )

    for (i in 1:length(samples)) {
        if (i == 1) {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                paste0('samples="', samples[i])
            )
        } else {
            tempShellScriptVector <- c(
                tempShellScriptVector,
                "\n", samples[i]
            )
        }
    }

    tempShellScriptVector <- c(
        tempShellScriptVector,
        '"', "\n",
        "\n",
        "\n",
        "#################################################################################", "\n",
        "##FUNCTIONS######################################################################", "\n",
        "#################################################################################", "\n",
        "\n",
        "wait_on_lsf() { ## wait on jobs{", "\n",
        "sleep 300", "\n",
        "n=`squeue --name=$project  | wc -l`", "\n",
        # n=n-1',
        "\n",
        "while [ $n -ne 1 ]", "\n",
        "do", "\n",
        "n=`squeue --name=$project  | wc -l`", "\n",
        # n=n-1',
        "\n",
        "((z=$n-1))", "\n",
        "#number of running", "\n",
        'echo "$project jobs ($projectID) running: $z"',
        "\n",
        "#number of pending", "\n",
        "sleep 300", "\n",
        "done", "\n",
        "}", "\n",
        "\n",
        "\n",
        "\n",
        "## End of function                                                             ##", "\n",
        "#################################################################################", "\n",
        "\n", "\n",
        "#################################################################################", "\n",
        "# Prere bam files for RNASeQC                                                   #", "\n",
        "#################################################################################", "\n",
        "#################################################################################", "\n",
        "# AddOrReplaceReadGroups                                                        #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="AddOrReplaceReadGroups"', "\n",
        "module load R/3.3.1-foss-2016b-bioc-3.3-libX11-1.6.3", "\n", "\n",
        'echo "module load R/3.3.1-foss-2016b-bioc-3.3-libX11-1.6.3" >> commands.txt', "\n",
        "module load picard/2.1.1-Java-1.8.0_112", "\n", "\n",
        'echo "module load picard/2.1.1-Java-1.8.0_112" >> commands.txt', "\n",
        'echo "redo headers on Tophat bam output"', "\n",
        'echo "#Submitted jobs" >> commands.txt ', "\n",
        '#projectID="headers"', "\n",
        "for sample in $samples", "\n",
        "   do ", "\n",
        '      echo "java -jar ${EBROOTPICARD}/picard.jar AddOrReplaceReadGroups \\', "\n",
        "      I=${alignDir}/${sample}.${samplesuffix} \\", "\n",
        "      O=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
        "      RGID=$sample \\", "\n",
        "      RGCN=CCCB \\", "\n",
        "      RGLB=lib1 \\", "\n",
        "      RGPL=ILLUMINA \\", "\n",
        "      RGPU=NA \\", "\n",
        '      RGSM=accepted_hits.bam" >> commands.txt', "\n",
        '      sbatch --time=12:00:00 --wrap "java -jar ${EBROOTPICARD}/picard.jar AddOrReplaceReadGroups \\', "\n",
        "      I=${alignDir}/${sample}.${samplesuffix} \\", "\n",
        "      O=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
        "      RGID=$sample \\", "\n",
        "      RGCN=TheFrancisCrickInstitute \\", "\n",
        "      RGLB=lib1 \\", "\n",
        "      RGPL=ILLUMINA \\", "\n",
        "      RGPU=NA \\", "\n",
        '      RGSM=accepted_hits.bam" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.addorreplacereadgroups.slurm >> commands.txt ', "\n",
        "   done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n", "\n",
        "#################################################################################", "\n",
        "# SortSam                                                                       #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="SortSam"', "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        'echo "SortSam co-ordinate sort" >>  commands.txt', "\n",
        'echo "SortSam output"', "\n",
        '#projectID="coordinate_sort"', "\n",
        "for sample in $samples", "\n",
        "   do", "\n",
        '      echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar SortSam \\', "\n",
        "      I=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
        "      O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
        "      SO=coordinate \\", "\n",
        '      TMP_DIR=\'pwd\'/tmp" >> commands.txt ', "\n",
        '      sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar SortSam \\', "\n",
        "      I=${alignDir}/${sample}.accepted_hits.readgroups.bam \\", "\n",
        "      O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
        "      SO=coordinate \\", "\n",
        '      TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.sortsam.slurm >> commands.txt ', "\n",
        "   done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n",
        "for sample in $samples", "\n",
        "do", "\n",
        'echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.bam" >> commands.txt  ', "\n",
        "rm ${alignDir}/${sample}.accepted_hits.readgroups.bam  ", "\n",
        "done", "\n",
        "\n",
        "#################################################################################", "\n",
        "# Reorder SAM                                                                   #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="ReorderSam"', "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        'echo "reorder reads to match contigs in the reference" >> commands.txt', "\n",
        'echo "Reorder reads to match contigs in the reference"', "\n",
        "for sample in $samples", "\n",
        "do	", "\n",
        'echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar ReorderSam \\', "\n",
        "I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
        "O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
        "REFERENCE=${genome_fa} \\", "\n",
        'TMP_DIR=\'pwd\'/tmp" >> commands.txt ', "\n",
        "\n",
        'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar ReorderSam \\', "\n",
        "I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam \\", "\n",
        "O=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
        "REFERENCE=${genome_fa} \\", "\n",
        'TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.reordersam.slurm >> commands.txt ', "\n",
        "\n",
        "done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n",
        "for sample in $samples", "\n",
        "   do", "\n",
        '      echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam" >> commands.txt', "\n",
        "      rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.bam", "\n",
        "   done", "\n",
        "\n",
        "#################################################################################", "\n",
        "# MarkDuplicates                                                                #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="MarkDuplicates"', "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        'projectID="markdups"', "\n",
        'echo "mark duplicates" >> commands.txt', "\n",
        'echo "mark duplicates"', "\n",
        "   for sample in $samples", "\n",
        "      do", "\n",
        '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar MarkDuplicates \\', "\n",
        "         I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
        "         O=${alignDir}/${sample}.d.bam \\", "\n",
        "         METRICS_FILE=${alignDir}/${sample}/dup_metrics.txt \\", "\n",
        '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
        "\n",
        '         sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar MarkDuplicates \\', "\n",
        "         I=${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam \\", "\n",
        "         O=${alignDir}/${sample}.d.bam \\", "\n",
        "         METRICS_FILE=${alignDir}/${sample}/dup_metrics.txt \\", "\n",
        '         TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.markduplicates.slurm >> commands.txt ', "\n",
        "      done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n",
        "##############################", "\n",
        "for sample in $samples", "\n",
        "   do", "\n",
        '      echo "rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam" >> commands.txt', "\n",
        "      rm ${alignDir}/${sample}.accepted_hits.readgroups.sorted.reordered.bam", "\n",
        "   done", "\n",
        "#################################################################################", "\n",
        "# Samtool indexing                                                              #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="Samtool indexing"', "\n",
        "module load SAMtools/1.3.1-foss-2016b", "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        'echo "module load SAMtools/1.3.1-foss-2016b" >> commands.txt', "\n",
        'echo "Samtool Indexing "', "\n",
        "for sample in $samples", "\n",
        "   do", "\n",
        '      echo "samtools index ${alignDir}/${sample}.d.bam" >> commands.txt', "\n",
        '      sbatch --time=12:00:00 --wrap "samtools index ${alignDir}/${sample}.d.bam" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.samtools.index.slurm >> commands.txt ', "\n",
        "   done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n"
    )

    ###########################################################################
    ## Add rnaseq metrics                                                    ##
    ## Standalone variant of createRNAseqQCscript(); here CollectRnaSeqMetrics precedes
    ## EstimateLibraryComplexity and RNA-SeQC gets 12 h instead of 48 h.
    if (refFlatFile != "" & ribosomalIntervalList != "") {
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#################################################################################", "\n",
            "# Run CollectRnaSeqMetrics                                                      #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="CollectRnaSeqMetrics"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'projectID="CollectRnaSeqMetrics"', "\n",
            'echo "CollectRnaSeqMetrics" >> commands.txt', "\n",
            'echo "CollectRnaSeqMetrics"', "\n",
            "   for sample in $samples", "\n",
            "      do", "\n",
            '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar CollectRnaSeqMetrics \\', "\n",
            "           I=${alignDir}/${sample}.d.bam \\", "\n",
            "           O=${alignDir}/${sample}.output.RNA_Metrics \\", "\n",
            paste0("           REF_FLAT=", refFlatFile, " \\"), "\n",
            paste0("           STRAND=", strandedness, " \\"), "\n",
            paste0("           RIBOSOMAL_INTERVALS=", ribosomalIntervalList, " \\"), "\n",
            '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
            "\n",
            "\n",
            'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar CollectRnaSeqMetrics \\', "\n",
            "           I=${alignDir}/${sample}.d.bam \\", "\n",
            "           O=${alignDir}/${sample}.output.RNA_Metrics \\", "\n",
            paste0("           REF_FLAT=", refFlatFile, " \\"), "\n",
            paste0("           STRAND=", strandedness, " \\"), "\n",
            paste0("           RIBOSOMAL_INTERVALS=", ribosomalIntervalList, " \\"), "\n",
            '           TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.rnaseqmetrics.slurm >> commands.txt ', "\n",
            "\n",
            "\n",
            "      done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "\n"
        )
    }
    ## End rnaseq metrics                                                    ##
    ###########################################################################

    ###########################################################################
    ## Estimate library complexity                                           ##

    tempShellScriptVector <- c(
        tempShellScriptVector,
        "#################################################################################", "\n",
        "# Run Estimate Library Complexity                                               #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="EstimateLibraryComplexity"', "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        'projectID="EstimateLibraryComplexity"', "\n",
        'echo "EstimateLibraryComplexity" >> commands.txt', "\n",
        'echo "EstimateLibraryComplexity"', "\n",
        "   for sample in $samples", "\n",
        "      do", "\n",
        '         echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar EstimateLibraryComplexity \\', "\n",
        "           I=${alignDir}/${sample}.d.bam \\", "\n",
        "           O=${alignDir}/${sample}.est_lib_complex_metrics.txt \\", "\n",
        '         TMP_DIR=\'pwd\'/tmp" >> commands.txt', "\n",
        "\n",
        "\n",
        'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTPICARD}/picard.jar EstimateLibraryComplexity \\', "\n",
        "           I=${alignDir}/${sample}.d.bam \\", "\n",
        "           O=${alignDir}/${sample}.est_lib_complex_metrics.txt \\", "\n",
        '           TMP_DIR=\'pwd\'/tmp" --job-name=$project -c 2 --mem-per-cpu=7000 -o logs/$sample.estimatelibrarycomplexity.slurm >> commands.txt ', "\n",
        "\n",
        "\n",
        "      done", "\n",
        "##wait on jobs", "\n",
        "wait_on_lsf", "\n",
        "\n",
        "\n"
    )


    ## Done estimating library complexity                                    ##
    ###########################################################################

    ###########################################################################
    ## Add infer experiment                                                  ##
    if (bedFile != "") {
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "#################################################################################", "\n",
            "# Run RNASeQC Infer_experiment                                                  #", "\n",
            "#################################################################################", "\n", "\n",
            'projectID="Infer_experiment"', "\n",
            'echo "###########################################################################################" >>  commands.txt', "\n",
            'projectID="Infer_experiment"', "\n",
            'echo "Infer_experiment" >> commands.txt', "\n",
            'echo "Infer_experiment"', "\n",
            "module purge;", "\n",
            "module load RSeQC/2.6.4-foss-2016b-Python-2.7.12-R-3.3.1;", "\n",
            "   for sample in $samples", "\n",
            "      do", "\n",
            paste0(
                'echo "infer_experiment.py -r ',
                bedFile,
                ' -i ${alignDir}/${sample}.d.bam > ${alignDir}/${sample}.infer_experiment.txt"  >> commands.txt \\'
            ),
            "\n",
            "\n",
            paste0(
                'sbatch --time=12:00:00 --wrap "infer_experiment.py -r ',
                bedFile,
                ' -i ${alignDir}/${sample}.d.bam > ${alignDir}/${sample}.infer_experiment.txt" --job-name=$project -c 1 --mem-per-cpu=7000 -o logs/$sample.infer_experiment.slurm >> commands.txt '
            ),
            "\n",
            "      done", "\n",
            "##wait on jobs", "\n",
            "wait_on_lsf", "\n",
            "\n",
            "\n"
        )
    }
    ## End rnaseq metrics                                                    ##
    ###########################################################################


    tempShellScriptVector <- c(
        tempShellScriptVector,
        "#################################################################################", "\n",
        "# Run RNASeqC                                                                   #", "\n",
        "#################################################################################", "\n", "\n",
        'projectID="RNAseQC"', "\n",
        'echo "###########################################################################################" >>  commands.txt', "\n",
        "module load RNA-SeQC/1.1.8-Java-1.7.0_80", "\n", "\n",
        'echo "module load RNA-SeQC/1.1.8-Java-1.7.0_80" >> commands.txt', "\n",
        'echo "make RNASeqC sample list"', "\n",
        "cd ${alignDir}", "\n",
        "\n",
        "if [ ! -d ${projectID} ]; then", "\n",
        "  mkdir ${projectID}", "\n",
        "fi", "\n",
        "\n",
        "\n",
        'echo "sample list" > ${alignDir}/${projectID}/sample.list', "\n",
        "for sample in $samples", "\n",
        "do", "\n",
        'echo -e "$sample\t${alignDir}/${sample}.d.bam\tNA" >>${alignDir}/${projectID}/sample.list', "\n",
        "done", "\n",
        "#wait", "\n",
        "\n",
        'echo "run RNA-seqQC"', "\n",
        "\n",
        "#RNASeqQC requires Java version 1.7 and does not run on the most recent version. ", "\n",
        "\n",
        'echo "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTRNAMINSEQC}/RNA-SeQC_v1.1.8.jar \\', "\n"
    )

    if (!paired.end) {
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "-singleEnd \\", "\n"
        )
    }

    tempShellScriptVector <- c(
        tempShellScriptVector,
        "-o ${alignDir}/${projectID}/ \\", "\n",
        "-r ${genome_fa} \\", "\n",
        "-s ${alignDir}/${projectID}/sample.list \\", "\n",
        "-t $GTFfile \\", "\n",
        "-gatkFlags '-S SILENT -U ALLOW_SEQ_DICT_INCOMPATIBILITY' \\", "\n",
        '-rRNA $rRNAfile " >> commands.txt', "\n",
        "\n",
        'sbatch --time=12:00:00 --wrap "java -Xmx10g -Djava.io.tmpdir=\'pwd\'/tmp -jar ${EBROOTRNAMINSEQC}/RNA-SeQC_v1.1.8.jar \\', "\n"
    )

    if (!paired.end) {
        tempShellScriptVector <- c(
            tempShellScriptVector,
            "-singleEnd \\", "\n"
        )
    }
    tempShellScriptVector <- c(
        tempShellScriptVector,
        "-o ${alignDir}/${projectID}/ \\", "\n",
        "-r ${genome_fa} \\", "\n",
        "-s ${alignDir}/${projectID}/sample.list \\", "\n",
        "-t $GTFfile \\", "\n",
        "-gatkFlags '-S SILENT -U ALLOW_SEQ_DICT_INCOMPATIBILITY' \\", "\n",
        '-rRNA $rRNAfile " --job-name=$project -c 1 --mem-per-cpu=7000 -o ${alignDir}/rnaseqc.slurm >> ${alignDir}/commands.txt ', "\n",
        "\n",
        "\n",
        "wait_on_lsf",
        "\n",
        "module purge; module use /camp/stp/babs/working/software/modules/all; module load multiqc/1.3-2016b-Python-2.7.12",
        "\n",
        ## NB: workdir is not a formal argument; it is looked up globally and errors if absent.
        paste0("multiqc ", workdir),
        "\n",
        "#end of file", "\n"
    )

    sink(paste0(project.code, ".rnaseqc.script.sh"))
    for (i in 1:length(tempShellScriptVector)) {
        cat(tempShellScriptVector[i])
    }
    sink()

    return(tempShellScriptVector)
}

###############################################################################
# End Create RNASeqQC script                                                   #
###############################################################################


###############################################################################
## (7b) createbulkRNASeqAnalysisBashScripts                                  ##
#' Assemble the complete bulk RNA-seq processing shell script
#'
#' @description
#' Top-level "scripts" step of the bulk RNA-seq house workflow (run after the
#' Part A project setup): adds FASTQ softlink commands, documentation lines,
#' the Trim Galore, FastQC/RSEM-STAR and QC sub-scripts to the `bioLOGIC`
#' object and writes the accumulated script to
#' `<localWorkDir><project_id>.documentationShell.script.sh`.
#'
#' @param obj A `bioLOGIC` object. The default `"biologic object"` is a
#'   placeholder string and must be replaced.
#' @param scriptVecSlot Character(1), default `"scriptVec"`. Slot that
#'   receives the softlink block. The sub-scripts and the written file always
#'   use slot `"scriptVec"`, irrespective of this argument.
#' @return The modified `bioLOGIC` object:
#'   * `scriptVecSlot`: softlink commands appended;
#'   * `scriptVec`: trim galore, alignment and QC scripts appended (see
#'     [createTrimGaloreShellScript()], [createAlignmentShellScript()],
#'     [createRNAseqQCscript()]);
#'   * `documentationVector`: FASTQ location and file names, alignment mode,
#'     strandedness and reference genome appended;
#'   * `dfDesign`: columns `FASTQ` and `FASTQ_trimgalore` added;
#'   * `parameterList`: `forward_prob`, `RSEMcountDataFile`,
#'     `RnaSQCbaseDataDir` and `RnaSQCBamSuffix` set.
#' @details
#' * Requires `dfDesign$original.NGS` (path in sequencing storage) and
#'   `dfDesign$NGS` (project file name); one `ln -s original.NGS NGS` per row.
#' * Requires `parameterList` entries `pathToSeqStorageFolder`, `paired.end`,
#'   `stranded`, `genome`, `release`, `localWorkDir`, `project_id`, plus those
#'   needed by the three sub-script functions.
#' * The written file contains the whole `scriptVec` slot, including anything
#'   added before this call.
#' @section Side effects:
#'   Writes `<localWorkDir><project_id>.documentationShell.script.sh` via
#'   `sink()`. Changes the working directory to `localWorkDir` (via
#'   [createAlignmentShellScript()]) without restoring it. Prints two lines
#'   with a `tr -d '\r'` hint for scripts created on Windows.
#' @note The FASTQ location/file name block is added to `documentationVector`
#'   twice.
#' @examples
#' \dontrun{
#' Obio <- createbulkRNASeqAnalysisBashScripts(
#'     obj = Obio,
#'     scriptVecSlot = "scriptVec"
#' )
#' }
#' @seealso [createTrimGaloreShellScript()], [createAlignmentShellScript()],
#'   [createRNAseqQCscript()], [createbulkRNASeqAnalysisNFcoreScript()]
#' @family pipeline scripts functions
#' @export
createbulkRNASeqAnalysisBashScripts <- function(
  obj = "biologic object",
  scriptVecSlot = "scriptVec"
) {
    ###############################################################################
    ## Create shell script to rename files                                       ##
    tempShellScriptVector <- as.vector(NULL, mode = "character")
    tempShellScriptVector <- c(
        tempShellScriptVector,
        "###############################################################################",
        "\n",
        "## Creating softlinks for fastq files in ASF seq storage                     ##",
        "\n"
    )

    ## One softlink per design row: original.NGS (sequencing storage) -> NGS (project name).
    for (i in 1:nrow(obj@dfDesign)) {
        string <- paste0(
            "ln -s ",
            obj@dfDesign$original.NGS[i],
            " ",
            obj@dfDesign$NGS[i]
        )

        tempShellScriptVector <- c(
            tempShellScriptVector,
            string,
            "\n"
        )
    }

    tempShellScriptVector <- c(
        tempShellScriptVector,
        "## Done creating softlinks to ASF seq storage                                ##",
        "\n",
        "###############################################################################",
        "\n",
        "\n",
        "\n",
        "\n"
    )


    ## Write to shell script ##
    # setwd(obj@parameterList$localWorkDir)
    # sink("create.fastq.softlinks.sh")

    # for (i in 1:length(tempShellScriptVector)){
    #    cat(tempShellScriptVector[i])
    # }

    # sink()

    ## Add to overall shell script documentation

    ## Remove end of line characters ##
    # print("Remove end of line characters: tr -d '\r' <create.fastq.softlinks.sh> conv.create.fastq.softlinks.sh")
    ## Run ##
    # print("sh conv.create.fastq.softlinks.sh")

    # awk '{ sub("\r$", ""); print }' windows.txt > unix.txt
    # awk 'sub("$", "\r")' unixfile.txt > winfile.txt

    ###############################################################################
    ## Create strings for documentation                                          ##
    ## fastq folder                                                              ##
    ## Create documentation module here                                          ##
    value <- c(
        paste0(
            "FASTQ file location:",
            unlist(obj@parameterList$pathToSeqStorageFolder)
        ),
        "FASTQ file names:",
        obj@dfDesign$original.NGS,
        "",
        "Project FASTQ file names:",
        obj@dfDesign$NGS,
        ""
    )

    obj <- add2vec(
        obj = obj,
        slot_name = "documentationVector",
        value = value
    )


    ## NB: value already went into documentationVector above; the extended value is added
    ## again below, so the FASTQ block appears twice.
    if (obj@parameterList$paired.end) {
        value <- c(
            value,
            "Alignment mode: paired-end"
        )
    } else {
        value <- c(
            value,
            "Alignment mode: single-end"
        )
    }

    if (obj@parameterList$stranded) {
        value <- c(
            value,
            "This is a stranded dataset"
        )
    } else {
        value <- c(
            value,
            "This is not a stranded dataset"
        )
    }

    value <- c(
        value,
        paste0(
            "Reference genome/transcriptome: ",
            obj@parameterList$genome,
            "-",
            obj@parameterList$release
        )
    )


    obj <- add2vec(
        obj,
        slot_name = "documentationVector",
        value = value
    )

    ###########################################################################
    ## Temporary adding tempshell script vec                                 ##

    obj <- add2vec(
        obj = obj,
        slot_name = scriptVecSlot,
        value = tempShellScriptVector
    )

    tempShellScriptVector <- ""

    ## Add here: automated creation of powerpoint slide.
    ## Powerpoint slides to be generated:
    ## Documentation slide
    ## MA plot for each comparison slide
    ## PCA plot slide
    ## Heatmap slide
    ## Sample names/specifications slide
    ## Cluster dendrogram slide
    ## RNASeqQC slide

    ## End create strings for documentation                                      ##
    ###############################################################################

    ###############################################################################
    # Create trim galore shell script                                             #
    ###############################################################################
    ## The three sub-scripts always use the default slot "scriptVec", not scriptVecSlot.
    obj <- createTrimGaloreShellScript(
        obj = obj
    )

    # If this shell script is created on a windows machine, don't forget to remove the end of line '\r' characters
    # print(
    #    paste0(
    #        "tr -d '\r' <",
    #        project.code,
    #        ".trimgalore.script.sh> conv.",
    #        project.code,
    #        ".trimgalore.script.sh"
    #    )
    # )


    # Write dfDesign to file so it can be re-read once the alignment is done
    # setwd(localWorkDir)
    # write.table(dfDesign, design.file, row.names= FALSE, sep="\t")


    ###############################################################################
    # Align                                                                       #
    ###############################################################################
    obj <- createAlignmentShellScript(
        obj = obj
    )

    # If this shell script is created on a windows machine, don't forget to remove the end of line '\r' characters
    # print(
    #     paste0(


    ###############################################################################
    # Prepare RNAseQC script                                                      #
    ###############################################################################
    obj <- createRNAseqQCscript(
        obj = obj,
        bamSuffix = "STAR.genome.bam",
        scriptVecSlot = "scriptVec"
    )


    # If this shell script is created on a windows machine, don't forget to remove the end of line '\r' characters
    # print(
    #     paste0(
    #         "tr -d '\r' <",
    #         project.code,
    #         ".rnaseqc.script.sh> conv.",
    #         project.code,
    #         ".rnaseqc.script.sh"
    #     )
    # )

    ## Add to shell script documentation vector ##

    ###############################################################################
    ## Produce shell script                                                      ##

    ## Write the whole scriptVec slot (including content added before this call).
    fn <- paste0(
        obj@parameterList$localWorkDir,
        obj@parameterList$project_id,
        ".documentationShell.script.sh"
    )

    sink(fn)

    scriptVec <- slot(obj, "scriptVec")
    for (i in 1:length(scriptVec)) {
        cat(scriptVec[i])
    }

    sink()

    ## use http://hilite.me/ for code conversion and display in script.php

    ## Done producing documentatin shell script                                  ##
    ###############################################################################

    print("If the script was created on a Windows machine remove end of line characters by running:")
    print(
        paste0(
            "tr -d '\r' <", obj@parameterList$project_id, ".documentationShell.script.sh> conv.", obj@parameterList$project_id, ".documentationShell.script.sh"
        )
    )

    # returnList <- list(
    #    "dfDesign" = dfDesign,
    #    "shellScriptVector" = shellScriptVector,
    #    "documentationVector" = documentationVector
    # )

    return(obj)
}
## Done listing project                                                      ##
###############################################################################

###############################################################################
## Function: (32) createSRAdownloadScript()                                       ##
#' Write a shell script to download an SRA study and convert it to FASTQ
#'
#' @description
#' Writes a bash script that mirrors an SRA study (SRP) from the NCBI
#' `sra-instant` FTP area with `wget`, runs `fastq-dump` per run through
#' Slurm and optionally downloads the GEO series matrix. "Scripts" stage
#' helper for preparing public data; see [createSRRdownloadScript()] for the
#' run-accession based variant.
#'
#' @param sra.id.vector Character(1). SRA study accession (e.g. `"SRP012345"`);
#'   also used as the output file prefix. The default `"sra.id.vector"` is a
#'   placeholder and must be replaced.
#' @param gse.id.vector Character(1), default `""`. GEO series accession; if
#'   non-empty, `wget`/`gunzip` commands for `<GSE>_series_matrix.txt.gz` are
#'   added.
#' @param datadir Character(1), default `""`. Download directory for the GEO
#'   series matrix (should end with `/`).
#' @param module.load.cmd Character(1). Shell command that makes the SRA
#'   toolkit available; default is a hard-coded `/camp/` module path
#'   (sratoolkit 2.8.2-1).
#' @param fastqDir Character(1), default `"./"`. Download and FASTQ output
#'   directory (should end with `/`).
#' @return Character(2): `"SRA project id:<sra.id.vector>"` and
#'   `"Download date/time:<date()>"`.
#' @details
#' * `wget -m ftp://ftp-trace.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByStudy/sra/SRP/<first 6 chars>/<SRP>/`,
#'   then the run folders are moved into `fastqDir`.
#' * For each run folder: `fastq-dump --gzip --skip-technical --readids --read-filter pass --dumpbase --split-files --origfmt`
#'   submitted with `sbatch` (1 core, 1000 MB) and a read-length check.
#' * GEO path: `geo/series/<first 5 chars of GSE>nnn/<GSE>/matrix/`.
#' @section Side effects:
#'   Writes `<sra.id.vector>.sra.download.instructions.sh` to the current
#'   working directory via `sink()`. Reads the global variable `project.code`.
#'   Prints two lines with a `tr -d '\r'` hint.
#' @note Requires a global variable `project.code`. Without it the function
#'   stops; since 0.1.0 the open `sink()` is closed on exit, so console output
#'   is no longer diverted to the script file. The NCBI `sra-instant` FTP
#'   layout used here may no longer be available.
#' @examples
#' \dontrun{
#' project.code <- "p123"
#' createSRAdownloadScript(
#'     sra.id.vector = "SRP012345",
#'     gse.id.vector = "GSE12345",
#'     datadir = "/path/to/project/data/",
#'     fastqDir = "/path/to/project/FASTQ_files/"
#' )
#' }
#' @seealso [createSRRdownloadScript()], [createConcatenateFASTQfilesShellScript()]
#' @family pipeline scripts functions
#' @export
createSRAdownloadScript <- function(
  sra.id.vector = "sra.id.vector",
  gse.id.vector = "",
  datadir = "",
  module.load.cmd = "module use /camp/stp/babs/working/software/modules/all;module load sratoolkit/2.8.2-1",
  fastqDir = "./"
) {
    ## Everything cat() below goes into <sra.id.vector>.sra.download.instructions.sh in the working directory.
    nSink <- sink.number()
    ## close the script file if the function fails before its own sink()
    on.exit(if (sink.number() > nSink) sink(), add = TRUE)
    sink(paste0(sra.id.vector, ".sra.download.instructions.sh"))
    cat("#!/bin/sh")
    cat("\n")
    cat("## Change into download directory ##")
    cat("\n")
    cat(paste0("cd ", fastqDir))
    cat("\n")
    cat(module.load.cmd)
    cat("\n")

    ## Download by project ##
    wget.cmd <- paste0(
        "wget -m ftp://ftp-trace.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByStudy/sra/SRP/",
        substr(sra.id.vector, 1, 6),
        "/",
        sra.id.vector,
        "/"
    )

    cat("## Download SRA library ##")
    cat("\n")
    cat(wget.cmd)
    cat("\n")


    mv.cmd <- paste0(
        "mv ",
        fastqDir,
        "ftp-trace.ncbi.nlm.nih.gov/sra/sra-instant/reads/ByStudy/sra/SRP/",
        substr(sra.id.vector, 1, 6),
        "/",
        sra.id.vector,
        "/* ./"
    )

    rm.cmd <- paste0(
        "rm -r ftp-trace.ncbi.nlm.nih.gov"
    )

    cat("## Organize files ##")
    cat("\n")
    cat(mv.cmd)
    cat("\n")
    cat(rm.cmd)
    cat("\n")

    ## Make list of folders ##


    # create an array with all the filer/dir inside ~/myDir
    arr.cmd <- paste0(
        "arr=(",
        "./",
        "*)"
    )

    cat("## Create sample array ##")
    cat("\n")
    cat(arr.cmd)
    cat("\n")

    ## fastq-dump command ##
    ## NB: project.code is not an argument of this function; it must exist as a global
    ## variable, otherwise this errors while the sink() above is still open.
    fastq.dump.cmd <- paste0(
        'sbatch --wrap "',
        "fastq-dump --outdir ",
        fastqDir,
        " --gzip --skip-technical  --readids --read-filter pass --dumpbase --split-files --origfmt $directory.sra",
        '" --job-name=',
        project.code,
        " -c 1 --mem-per-cpu=1000 -o ",
        "fastqdump.slurm >> commands.txt"
    )

    # iterate through array using a counter
    ## convert to FASTQ ##

    cat("for ((i=0; i<${#arr[@]}; i++)); do")
    cat("\n")
    cat("  #do something to each element of array")
    cat("\n")
    cat('  echo "Processing ${arr[$i]} ..."')
    cat("\n")
    cat("  directory=${arr[$i]}")
    cat("\n")
    cat("  mv $directory/* ./")
    cat("\n")
    cat("  rm -r $directory")
    cat("\n")
    cat("  ## fastq-dump cmd")
    cat("\n")
    cat(module.load.cmd)
    cat("\n")
    cat(fastq.dump.cmd)
    cat("\n")
    cat("  ## Estimating read length ##")
    cat("\n")
    cat("filename=$directory__pass_1.fastq.gz")
    cat("\n")
    cat('if [ -f "$filename" ];')
    cat("\n")
    cat("then")
    cat("\n")
    cat("zcat $filename | awk 'NR%2==0' | awk '{print length($1)}' | head")
    cat("\n")
    cat(" fi")
    cat("\n")

    cat("filename=$directory__pass_1.fastq.gz")
    cat("\n")
    cat('if [ -f "$filename" ];')
    cat("\n")
    cat("then")
    cat("\n")
    cat("zcat $filename | awk 'NR%2==0' | awk '{print length($1)}' | head")
    cat("\n")
    cat("fi")
    cat("\n")


    cat("done")
    cat("\n")
    cat("## Output files will be named like SRR2979627_pass_1.fastq.gz")
    cat("\n")

    ## GEO series path uses the first 5 characters + 'nnn' (correct only for 5-digit GSE IDs).
    if (gse.id.vector != "") {
        cat("Get GSE annotation")
        cat("\n")
        cat(
            paste0(
                "wget https://ftp.ncbi.nlm.nih.gov/geo/series/",
                substr(gse.id.vector, 1, 5),
                "nnn/",
                substr(gse.id.vector, 1, 10),
                "/matrix/",
                gse.id.vector,
                "_series_matrix.txt.gz -O ",
                datadir
            )
        )
        cat("\n")

        cat(
            paste0(
                "gunzip ",
                datadir,
                gse.id.vector,
                "_series_matrix.txt.gz"
            )
        )
        cat("\n")
    }

    sink()

    ## create documentation
    sra.docu.vec <- c(
        paste0("SRA project id:", sra.id.vector),
        paste0("Download date/time:", date())
    )

    print("If this shell script was generated on a windows computer run:")
    print(paste0("tr -d '\r' <", paste0(sra.id.vector, ".sra.download.instructions.sh"), "> conv.", paste0(sra.id.vector, ".sra.download.instructions.sh")))

    return(sra.docu.vec)
}

## For ERA downloads use: For example, the files submitted in the SRA Submission ERA007448 are available at: ftp://ftp.sra.ebi.ac.uk/vol1/ERA007/ERA007448/


## End of function: createSRAdownloadScript()                                ##
###############################################################################

###############################################################################
## Function: (32b) createSRRdownloadScript()                                       ##
#' Write a shell script to download SRA runs with fastq-dump
#'
#' @description
#' Writes a bash script that configures the SRA toolkit download location and
#' submits one `fastq-dump` Slurm job per SRR run accession, optionally
#' followed by download of the GEO series matrix. "Scripts" stage helper for
#' preparing public data for the house workflow.
#'
#' @param srr.id.vector Character vector of SRA run accessions
#'   (e.g. `c("SRR2979627", "SRR2979628")`). The default is a placeholder.
#' @param sra.id.vector Character(1). Study accession, used as output file
#'   prefix and in a comment line. The default is a placeholder.
#' @param gse.id.vector Character(1), default `""`. GEO series accession; if
#'   non-empty, `wget`/`gunzip` commands for the series matrix are added.
#' @param datadir Character(1), default `""`. Directory for the GEO series
#'   matrix (should end with `/`).
#' @param module.load.cmd Character(1). Shell command that makes the SRA
#'   toolkit available; default is a hard-coded `/camp/` module path
#'   (sratoolkit 2.8.2-1).
#' @param fastqDir Character(1), default `"./"`. Used for `vdb-config`
#'   repository paths and as `fastq-dump --outdir`.
#' @param project.code Character(1), default `"project.code"` (placeholder).
#'   Slurm job name.
#' @return Character vector of script lines (one element per line, no `"\n"`
#'   elements), ending with `"# SRA project id:<sra.id.vector>"` and
#'   `"# Download date/time:<date()>"`.
#' @details
#' * `vdb-config --set` for `/repository/user/default-path` and
#'   `/repository/user/main/public/root` to `fastqDir`.
#' * Bash array of the accessions; per accession
#'   `fastq-dump --outdir <fastqDir> --gzip --skip-technical --readids --read-filter pass --dumpbase --split-files --origfmt`
#'   via `sbatch` (12 h, 1 core, 1000 MB, log `fastqdump.slurm`).
#' * Output files are named like `SRR2979627_pass_1.fastq.gz`.
#' * GEO path: `geo/series/<first 5 chars of GSE>nnn/<GSE>/matrix/`.
#' @section Side effects:
#'   Writes `<sra.id.vector>.srr.download.instructions.sh` to the current
#'   working directory via `sink()` (not protected by `on.exit()`). Prints two
#'   lines with a `tr -d '\r'` hint.
#' @examples
#' \dontrun{
#' scriptVec <- createSRRdownloadScript(
#'     srr.id.vector = c("SRR2979627", "SRR2979628"),
#'     sra.id.vector = "SRP066756",
#'     fastqDir = "/path/to/project/FASTQ_files/",
#'     project.code = "p123"
#' )
#' }
#' @seealso [createSRAdownloadScript()], [createConcatenateFASTQfilesShellScript()]
#' @family pipeline scripts functions
#' @export
createSRRdownloadScript <- function(
  srr.id.vector = "srr.id.vector",
  sra.id.vector = "sra.id.vector",
  gse.id.vector = "",
  datadir = "",
  module.load.cmd = "module use /camp/stp/babs/working/software/modules/all;module load sratoolkit/2.8.2-1",
  fastqDir = "./",
  project.code = "project.code"
) {
    scriptVec <- as.vector(NULL, mode = "character")
    scriptVec <- c(
        scriptVec,
        "#!/bin/sh",
        "\n",
        "## Change into download directory ##",
        module.load.cmd,
        "\n",
        paste0("vdb-config --set /repository/user/default-path=", fastqDir),
        "\n",
        paste0("vdb-config --set /repository/user/main/public/root=", fastqDir),
        "\n",
        "\n"
    )

    # create an array with all the filer/dir inside ~/myDir
    ## Bash array of run accessions iterated by the loop below.
    srrIDstoDownload <- paste(srr.id.vector, collapse = " ")
    arr.cmd <- paste0(
        "arr=(", srrIDstoDownload, ")"
    )

    scriptVec <- c(
        scriptVec,
        "## Create sample array ##",
        arr.cmd,
        "\n"
    )


    ## fastq-dump command ##
    fastq.dump.cmd <- paste0(
        'sbatch --time=12:00:00 --wrap "',
        "fastq-dump --outdir ",
        fastqDir,
        " --gzip --skip-technical  --readids --read-filter pass --dumpbase --split-files --origfmt $file",
        '" --job-name=',
        project.code,
        " -c 1 --mem-per-cpu=1000 -o ",
        "fastqdump.slurm >> commands.txt"
    )

    # iterate through array using a counter
    ## convert to FASTQ ##

    scriptVec <- c(
        scriptVec,
        "for ((i=0; i<${#arr[@]}; i++)); do",
        "  #do something to each element of array",
        '  echo "Processing ${arr[$i]} ..."',
        "  file=${arr[$i]}",
        ## NB: fastqDir is emitted as its own uncommented line here.
        paste0("#  mv $directory/* "), fastqDir,
        "#  rm -r $file",
        "  ## fastq-dump cmd",
        module.load.cmd,
        fastq.dump.cmd,
        "  ## Estimating read length ##",
        "filename=$directory__pass_1.fastq.gz",
        'if [ -f "$filename" ];',
        "then",
        "zcat $filename | awk 'NR%2==0' | awk '{print length($1)}' | head",
        "fi",
        "done",
        "## Output files will be named like SRR2979627_pass_1.fastq.gz"
    )


    if (gse.id.vector != "") {
        scriptVec <- c(
            scriptVec,
            "Get GSE annotation",
            paste0(
                "wget https://ftp.ncbi.nlm.nih.gov/geo/series/",
                substr(gse.id.vector, 1, 5),
                "nnn/",
                substr(gse.id.vector, 1, 10),
                "/matrix/",
                gse.id.vector,
                "_series_matrix.txt.gz -O ",
                datadir
            ),
            paste0(
                "gunzip ",
                datadir,
                gse.id.vector,
                "_series_matrix.txt.gz"
            )
        )
    }

    scriptVec <- c(
        scriptVec,
        paste0("# SRA project id:", sra.id.vector),
        paste0("# Download date/time:", date())
    )

    ## Create shell script
    ## Each element becomes one line of the file.
    sink(paste0(sra.id.vector, ".srr.download.instructions.sh"))

    for (i in 1:length(scriptVec)) {
        cat(scriptVec[i])
        cat("\n")
    }

    sink()
    ## Done

    print("If this shell script was generated on a windows computer run:")
    print(paste0("tr -d '\r' <", paste0(sra.id.vector, ".srr.download.instructions.sh"), "> conv.", paste0(sra.id.vector, ".srr.download.instructions.sh")))

    return(scriptVec)
}

## End of function ##


## Done function update                                                      ##
###############################################################################


###############################################################################
# (4) createRMDscript                                                         #
###############################################################################
#' Render the accumulated script vector with knitr::spin
#'
#' @description
#' Writes the script lines stored in the `scriptVec` slot to `script.txt`,
#' each element prefixed with `#<index>#  `, and renders that file with
#' `knitr::spin()`. Documentation helper of the "scripts" stage.
#'
#' @param obj A `bioLOGIC` object. Used only when no object named `Obio`
#'   exists: the function reads `Obio` (house templates) if it can be found.
#' @return The value of `knitr::spin("script.txt")` with its defaults, i.e. the
#'   path of the rendered output document.
#' @details
#' * Because every element is prefixed with `#<index>#`, every line of
#'   `script.txt` is an R comment, so `spin()` evaluates no shell code.
#' @section Side effects:
#'   Reads the variable `Obio` if it exists. Writes `script.txt` and the
#'   `spin()` output (e.g. `script.md`/`script.html`) to the current working
#'   directory. Attaches knitr with `library(knitr)`.
#' @note Used to fail unless a global object named `Obio` existed; it now
#'   falls back to `obj`.
#' @examples
#' \dontrun{
#' Obio <- createbulkRNASeqAnalysisBashScripts(obj = Obio)
#' createRMDscript(obj = Obio)
#' }
#' @seealso [createbulkRNASeqAnalysisBashScripts()]
#' @family pipeline scripts functions
#' @export
setGeneric(
    name = "createRMDscript",
    def = function(obj # ,
                   # scriptVecSlot = "scriptVec"
    ) {
        ## Reads an object named Obio (as in the house templates); if none exists, obj is used.
        if (!exists("Obio")) {
            Obio <- obj
        }
        scriptVec <- as.vector(Obio@scriptVec)

        sink("script.txt")
        for (i in 1:length(scriptVec)) {
            ## Prefix each element with #<index># so spin() treats the shell lines as R comments.
            cat(paste0("#", i, "#  "))
            cat(scriptVec[i])
        }
        sink()

        ## Attaches knitr to the search path.
        library(knitr)
        # (s = system.file("examples", "knitr-spin.R", package = "knitr"))
        spin("script.txt") # default markdown
        # o = spin(s, knit = FALSE)  # convert to Rmd only
        # knit2html(o)  # compile to HTML
    }
)
## End: assembleBiologicProject                                              ##
###############################################################################


###############################################################################
## (7c) createbulkRNASeqAnalysisNFcoreScript                                 ##
#' Write an nf-core/rnaseq submission script
#'
#' @description
#' Writes a bash script that submits the nf-core/rnaseq pipeline (release 3.6,
#' STAR-RSEM aligner, `crick` profile) through Slurm. "Scripts" stage
#' alternative to [createbulkRNASeqAnalysisBashScripts()].
#'
#' @param outdir Character(1). nf-core `--outdir`; default is a placeholder.
#' @param genomeFa Character(1). Genome FASTA for `--fasta`; default is a
#'   placeholder.
#' @param GTFfile Character(1). Annotation for `--gtf`; default is a
#'   placeholder.
#' @param project_id Character(1), default `"RN20202"`. Used in the Slurm job
#'   name `NFCR_<project_id>`.
#' @param scriptOutdir Character(1) or `NULL` (default). Directory the script
#'   is written to; `NULL` means `outdir`. Must end with `/` because it is
#'   pasted directly before the file name.
#' @param NFcoreSettingsFN Character(1). nf-core sample sheet passed to
#'   `--input`; default is a placeholder.
#' @param scriptVecSlot Character(1), default `"scriptVec"`. Unused.
#' @return Invisibly, the character(1) message
#'   `"NF-core script created in: <scriptOutdir>nf.core.script.sh"` (the value
#'   of the final `print()`).
#' @details
#' The script loads Nextflow 21.10.3 and Singularity 3.6.4, redirects
#' `NXF_WORK` from `/camp/stp/babs/working/` to `/camp/stp/babs/scratch/`,
#' sets the nf-core Singularity cache and submits
#' `nextflow run nf-core/rnaseq -r 3.6` with `sbatch` (12 h, 12 cores,
#' 7000 MB per core, log `NFC.slurm`). Notification e-mail and CAMP paths are
#' hard-coded.
#' @section Side effects:
#'   Writes `<scriptOutdir>nf.core.script.sh` via `sink()` (not protected by
#'   `on.exit()`) and prints its location.
#' @examples
#' \dontrun{
#' createbulkRNASeqAnalysisNFcoreScript(
#'     outdir = "/path/to/project/nf_core_output/",
#'     genomeFa = "/path/to/genome.fa",
#'     GTFfile = "/path/to/genes.gtf",
#'     project_id = "RN20202",
#'     NFcoreSettingsFN = "/path/to/samplesheet.csv"
#' )
#' }
#' @seealso [createbulkRNASeqAnalysisBashScripts()]
#' @family pipeline scripts functions
#' @export
createbulkRNASeqAnalysisNFcoreScript <- function(
  outdir = "script_output_directory",
  genomeFa = "genomeFa",
  GTFfile = "GTFfile",
  project_id = "RN20202",
  scriptOutdir = NULL,
  NFcoreSettingsFN = "path/to/NF/core/settings",
  scriptVecSlot = "scriptVec"
) {
    if (is.null(scriptOutdir)) {
        scriptOutdir <- outdir
    }

    tempShellScriptVector <- as.vector(NULL, mode = "character")
    tempShellScriptVector <- c(
        tempShellScriptVector,
        "###############################################################################",
        "\n",
        "## Creating NF-core bulk RNA-Seq cript                                       ##",
        "\n",
        "module purge",
        "module load Nextflow/21.10.3",
        "module load Singularity/3.6.4",
        "",
        ## Nextflow work dir is redirected from working/ to scratch/ (CAMP-era paths).
        "export NXF_WORK=`echo $PWD/work/ | sed 's:^/camp/stp/babs/working/:/camp/stp/babs/scratch/:'`",
        "if [ ! -d '$NXF_WORK' ]; then",
        "    ln -s $NXF_WORK .",
        "fi",
        "export NXF_SINGULARITY_CACHEDIR=/camp/apps/misc/stp/babs/nf-core/singularity/rnaseq/3.6/",
        "",
        "sbatch --time=12:00:00 --wrap ' \\",
        "nextflow run nf-core/rnaseq \\",
        "-r 3.6 \\",
        paste0("--input ", NFcoreSettingsFN, " \\"),
        paste0("--outdir ", outdir, " \\"),
        "-profile crick \\",
        "--aligner star_rsem \\",
        "--email stefan.boeing@crick.ac.uk \\",
        paste0("--fasta ", genomeFa, " \\"),
        paste0("--gtf ", GTFfile, " \\"),
        paste0(
            "' --job-name=NFCR_",
            project_id, " -c 12 --mem-per-cpu=7000 -o NFC.slurm"
        )
    )

    ## scriptOutdir is pasted without a separator and must end with '/'.
    sink(paste0(scriptOutdir, "nf.core.script.sh"))

    scriptVec <- tempShellScriptVector
    for (i in 1:length(scriptVec)) {
        cat(scriptVec[i])
        cat("\n")
    }

    sink()

    print(paste0("NF-core script created in: ", scriptOutdir, "nf.core.script.sh"))
}
