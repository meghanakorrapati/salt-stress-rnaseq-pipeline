#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

include { FASTQC       } from './modules/fastqc.nf'
include { STAR_INDEX   } from './modules/star_index.nf'
include { STAR_ALIGN   } from './modules/star_align.nf'
include { FEATURECOUNTS } from './modules/featurecounts.nf'
include { DESEQ2       } from './modules/deseq2.nf'
include { MULTIQC      } from './modules/multiqc.nf'

workflow {

    if (!params.samplesheet) error "Please provide --samplesheet (CSV with sample,condition,fastq_1)"
    if (!params.genome)      error "Please provide --genome (reference FASTA)"
    if (!params.gtf)         error "Please provide --gtf (GTF annotation)"

    samplesheet_ch = Channel
        .fromPath(params.samplesheet, checkIfExists: true)

    reads_ch = samplesheet_ch
        .splitCsv(header: true)
        .map { row -> tuple(row.sample, row.condition, file("${params.test_data_dir}/${row.fastq_1}", checkIfExists: true)) }

    genome_ch = Channel.fromPath(params.genome, checkIfExists: true)
    gtf_ch    = Channel.fromPath(params.gtf, checkIfExists: true)

    FASTQC(reads_ch)

    STAR_INDEX(genome_ch, gtf_ch)

    STAR_ALIGN(reads_ch, STAR_INDEX.out.index.first())

    bams_ch = STAR_ALIGN.out.bam
        .map { sample, condition, bam -> bam }
        .collect()

    FEATURECOUNTS(bams_ch, gtf_ch)

    DESEQ2(FEATURECOUNTS.out.counts, samplesheet_ch)

    multiqc_inputs = FASTQC.out.reports
        .mix(STAR_ALIGN.out.log)
        .mix(FEATURECOUNTS.out.summary)
        .collect()

    MULTIQC(multiqc_inputs)
}
