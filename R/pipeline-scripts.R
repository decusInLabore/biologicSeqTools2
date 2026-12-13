## Done preparing RSEM matrix                                                ##
###############################################################################

#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#'
#'
setGeneric(
    name = "createRNAseqQCscript",
    def = function(obj = "biologic objec",
                   scriptVecSlot = "scriptVec",
                   bamSuffix = "STAR.genome.bam") {
        obj@parameterList$RnaSQCbaseDataDir <- paste0(
            obj@parameterList$workdir, "RSEM/Ensembl"
        )

        obj@parameterList$RnaSQCBamSuffix <- bamSuffix

        tempShellScriptVector <- as.vector(NULL, mode = "character")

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
            #' n=n-1',
            "\n",
            "while [ $n -ne 1 ]", "\n",
            "do", "\n",
            "n=`squeue --name=$project  | wc -l`", "\n",
            #' n=n-1',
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
createConcatenateFASTQfilesShellScript <- function(
  dfConCat = "dataframe with SRR inut and SRX output file names"
) {
    ## Determine need to concatenate ##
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
hpcClusterSubmisison <- function(
  CMDstring = "ls",
  jobname = "SBhpcRun",
  cores = 1,
  memPerCpu = 7000,
  logFN = "report.file.slurm",
  commands.text.file = "commands.txt"
) {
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

setGeneric(
    name = "hpcClusterSubmission",
    def = function(obj) {}
)


###############################################################################
# (4) create.trim.galore.shell.script                                         #
###############################################################################
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "createTrimGaloreShellScript",
    def = function(obj,
                   scriptVecSlot = "scriptVec") {
        tempShellScriptVector <- as.vector(NULL, mode = "character")
        ## Parameters ##
        FASTQ <- unique(obj@dfDesign$sample.id)
        obj@dfDesign$FASTQ <- obj@dfDesign$sample.id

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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
        FASTQ <- unique(obj@dfDesign[, obj@parameterList$AlignFASTQcolumn])
        sample.id <- unique(obj@dfDesign$sample.id)


        # Create design file
        # Start making a shell script that dispatches all samples for FASTQC and RSEM alignment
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#'
#'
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
        #' n=n-1',
        "\n",
        "while [ $n -ne 1 ]", "\n",
        "do", "\n",
        "n=`squeue --name=$project  | wc -l`", "\n",
        #' n=n-1',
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
#' @title A method
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title createSRAdownloadScript
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
createSRAdownloadScript <- function(
  sra.id.vector = "sra.id.vector",
  gse.id.vector = "",
  datadir = "",
  module.load.cmd = "module use /camp/stp/babs/working/software/modules/all;module load sratoolkit/2.8.2-1",
  fastqDir = "./"
) {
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
#' @title createSRRdownloadScript
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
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
#' @title createRMDscript
#'
#' @description Method description
#' @param agree TBD
#' @keywords TBD
#' @export
#'
#'
setGeneric(
    name = "createRMDscript",
    def = function(obj # ,
                   # scriptVecSlot = "scriptVec"
    ) {
        scriptVec <- as.vector(Obio@scriptVec)

        sink("script.txt")
        for (i in 1:length(scriptVec)) {
            cat(paste0("#", i, "#  "))
            cat(scriptVec[i])
        }
        sink()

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
#' @title createbulkRNASeqAnalysisNFcoreScript
#'
#' @description Creates NF-core script
#' @param outdir NF core output directory
#' @param NFcoreSettingsFN Path for NF core settings file
#' @param scriptVecSlot Script vector slot
#' @param genomeFa genomeFa file
#' @param GTFfile GTFfile
#' @param project_id ProjectID
#' @param scriptOutdir Scriptoutputdirectory
#' @export
#'
#'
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

    sink(paste0(scriptOutdir, "nf.core.script.sh"))

    scriptVec <- tempShellScriptVector
    for (i in 1:length(scriptVec)) {
        cat(scriptVec[i])
        cat("\n")
    }

    sink()

    print(paste0("NF-core script created in: ", scriptOutdir, "nf.core.script.sh"))
}
