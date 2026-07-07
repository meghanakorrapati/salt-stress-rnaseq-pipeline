process DESEQ2 {
    tag "deseq2"
    publishDir "${params.outdir}/deseq2", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    path counts
    path samplesheet

    output:
    path "DE_results.csv", emit: results
    path "normalized_counts.csv", emit: normalized_counts
    path "*.pdf", emit: plots

    script:
    """
    deseq2_analysis.R \\
        --counts ${counts} \\
        --samplesheet ${samplesheet} \\
        --condition_col condition \\
        --reference_level control \\
        --treatment_level salt_stress \\
        --outdir .
    """
}
