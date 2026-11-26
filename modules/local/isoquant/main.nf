process ISOQUANT {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/isoquant:4.0.0--pyh106432d_0'
        : 'biocontainers/isoquant:4.0.0--pyh106432d_0'}"

    input:
    tuple val(meta), path(bam), path(index)
    tuple val(meta2), path(genome), path(fai)
    path annotation

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def genedb_cmd = annotation ? "--genedb ${annotation}" : ''

    """
    isoquant --threads ${task.cpus} \\
    --reference ${genome} \\
    ${genedb_cmd} \\
    --bam ${bam} \\
    --prefix ${prefix} \\
    ${args} \\
    -o ./
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix}
    touch ${prefix}/${prefix}.transcript_models.gtf
    touch ${prefix}/${prefix}.gene_counts.tsv
    """

    output:
    tuple val(meta), path("${meta.id}/*"), emit: out
    tuple val("${task.process}"), val("isoquant"), eval("isoquant --version | cut -d ' ' -f 2"), topic: versions, emit: versions
}
