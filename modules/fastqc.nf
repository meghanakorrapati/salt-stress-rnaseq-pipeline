process FASTQC {
    tag "$sample"
    publishDir "${params.outdir}/fastqc", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    tuple val(sample), val(condition), path(fastq)

    output:
    path "*_fastqc.{zip,html}", emit: reports

    script:
    """
    fastqc --quiet --threads ${task.cpus} ${fastq}
    """
}
