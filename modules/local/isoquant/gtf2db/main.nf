process ISOQUANT_GTF2DB {
    tag "${annotation}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/isoquant:4.0.0--pyh106432d_0'
        : 'biocontainers/isoquant:4.0.0--pyh106432d_0'}"

    input:
    path annotation

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def clean_name = annotation.name.replaceAll('\\.(gz|gzip|bgz)$', '').replaceAll('\\.(gtf|gff|gff3|db)$', '')
    def prefix = task.ext.prefix ?: clean_name

    """
    if [[ "${annotation}" == *.db ]]; then
        if [[ "${annotation}" != "${prefix}.db" ]]; then
            ln -s "${annotation}" "${prefix}.db"
        fi
    else
        tmp_base="\${TMPDIR:-/tmp}"
        if [[ ! -d "\$tmp_base" || ! -w "\$tmp_base" ]]; then
            tmp_base="/tmp"
        fi
        tmp_dir=\$(mktemp -d "\$tmp_base/isoquant_gtf2db.XXXXXX")
        trap 'rm -rf "\$tmp_dir"' EXIT

        python -m isoquant_lib.gtf2db \\
            --input "${annotation}" \\
            --output "\$tmp_dir/${prefix}.db" \\
            ${args}

        mv "\$tmp_dir/${prefix}.db" "./${prefix}.db"
    fi
    """

    stub:
    def clean_name = annotation.name.replaceAll('\\.(gz|gzip|bgz)$', '').replaceAll('\\.(gtf|gff|gff3|db)$', '')
    def prefix = task.ext.prefix ?: clean_name
    """
    touch "${prefix}.db"
    """

    output:
    path "*.db", includeInputs: true, emit: db
    tuple val("${task.process}"), val("isoquant"), eval("isoquant --version | cut -d ' ' -f 2"), topic: versions, emit: versions
}
