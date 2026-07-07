process MULTIQC {
    tag "multiqc"
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    path '*'

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_report_data", emit: data

    script:
    """
    multiqc . --filename multiqc_report.html
    """
}
