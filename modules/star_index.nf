process STAR_INDEX {
    tag "star_index"
    publishDir "${params.outdir}/star_index", mode: 'copy'

    conda "${moduleDir}/../environment.yml"
    container params.container

    input:
    path genome_fasta
    path gtf

    output:
    path "star_index", emit: index

    script:
    """
    # Scale down --genomeSAindexNbases for small/synthetic genomes, per STAR
    # manual recommendation: min(14, log2(GenomeLength)/2 - 1)
    genome_length=\$(grep -v '^>' ${genome_fasta} | tr -d '\\n' | wc -c)
    sa_index_bases=\$(python3 -c "import math; print(min(14, int(math.log2(\$genome_length)/2 - 1)))")

    mkdir -p star_index
    STAR \\
        --runMode genomeGenerate \\
        --genomeDir star_index \\
        --genomeFastaFiles ${genome_fasta} \\
        --sjdbGTFfile ${gtf} \\
        --sjdbOverhang ${params.read_length - 1} \\
        --genomeSAindexNbases \${sa_index_bases} \\
        --runThreadN ${task.cpus}
    """
}
