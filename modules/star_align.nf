process STAR_ALIGN {
    tag "$sample"
    publishDir "${params.outdir}/star_align", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    tuple val(sample), val(condition), path(fastq)
    path index

    output:
    tuple val(sample), val(condition), path("${sample}.sorted.bam"), emit: bam
    path "${sample}_Log.final.out", emit: log

    script:
    """
    STAR \\
        --runMode alignReads \\
        --genomeDir ${index} \\
        --readFilesIn ${fastq} \\
        --readFilesCommand zcat \\
        --outSAMtype BAM SortedByCoordinate \\
        --outFileNamePrefix ${sample}_ \\
        --runThreadN ${task.cpus}

    mv ${sample}_Aligned.sortedByCoord.out.bam ${sample}.sorted.bam
    samtools index ${sample}.sorted.bam
    """
}
