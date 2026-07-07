process FEATURECOUNTS {
    tag "featurecounts"
    publishDir "${params.outdir}/featurecounts", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    path bams
    path gtf

    output:
    path "counts.txt", emit: counts
    path "counts.txt.summary", emit: summary

    script:
    """
    featureCounts \\
        -T ${task.cpus} \\
        -a ${gtf} \\
        -o counts.txt \\
        -s 0 \\
        ${bams}
    """
}
