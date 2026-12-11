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
    def has_annotation = annotation ? 'true' : 'false'
    def chrom_list = meta.chroms ? (meta.chroms instanceof Collection ? meta.chroms : [meta.chroms]) : []
    def split_mode = chrom_list ? 'true' : 'false'
    def chrom_str = chrom_list.join('\n')

    """
    tmp_base="\${TMPDIR:-/tmp}"
    if [[ ! -d "\$tmp_base" || ! -w "\$tmp_base" ]]; then
        tmp_base="/tmp"
    fi
    tmp_dir=\$(mktemp -d "\$tmp_base/isoquant_run.XXXXXX")
    trap 'rm -rf "\$tmp_dir"' EXIT

    genedb_arg=""
    local_ann=""
    if [[ "${has_annotation}" == "true" ]]; then
        if [[ "${annotation}" == *.db ]]; then
            cp -L "${annotation}" "\$tmp_dir/${annotation}"
            local_ann="\$tmp_dir/${annotation}"
        else
            local_ann="${annotation}"
        fi
        genedb_arg="--genedb \$local_ann"
    fi

    mkdir -p "${prefix}"

    if [[ "${split_mode}" == "true" ]]; then
        cat << 'CHREOF' > "\$tmp_dir/req_chroms.txt"
${chrom_str}
CHREOF

        python3 - "${bam}" "\$local_ann" "\$tmp_dir/req_chroms.txt" "${prefix}/.unmapped_count" > "\$tmp_dir/valid_chroms.txt" << 'PYEOF'
import sys
import sqlite3
import pysam

bam_path, ann_path, req_file, unmapped_out = sys.argv[1:5]
with open(req_file) as fh:
    req_chroms = [line.strip() for line in fh if line.strip()]

with pysam.AlignmentFile(bam_path, "rb", require_index=True) as bam:
    bam_refs = set(bam.references)
    unmapped = bam.unmapped

with open(unmapped_out, "w") as ufh:
    ufh.write(f"{unmapped}\\n")

db_refs = None
if ann_path and ann_path.endswith(".db"):
    conn = sqlite3.connect(f"file:{ann_path}?mode=ro", uri=True)
    try:
        db_refs = {row[0] for row in conn.execute("SELECT DISTINCT seqid FROM features") if row[0]}
    finally:
        conn.close()

valid = [c for c in req_chroms if c in bam_refs and (db_refs is None or c in db_refs)]
if valid:
    print(" ".join(valid))
PYEOF

        valid_chrs=\$(cat "\$tmp_dir/valid_chroms.txt")
        if [[ -z "\$valid_chrs" ]]; then
            echo "No overlapping chromosomes between BAM, genome and annotation in batch ${prefix}; skipping."
            touch "${prefix}/.empty_batch"
        else
            read -r -a chr_arr <<< "\$valid_chrs"
            eff_cpus=${task.cpus}
            if (( \${#chr_arr[@]} < eff_cpus )); then
                eff_cpus=\${#chr_arr[@]}
            fi
            if (( eff_cpus < 1 )); then
                eff_cpus=1
            fi

            isoquant --threads "\$eff_cpus" \\
                --reference "${genome}" \\
                \$genedb_arg \\
                --bam "${bam}" \\
                --prefix "${prefix}" \\
                --process_only_chr \${chr_arr[@]} \\
                ${args} \\
                -o ./
        fi
    else
        isoquant --threads ${task.cpus} \\
            --reference "${genome}" \\
            \$genedb_arg \\
            --bam "${bam}" \\
            --prefix "${prefix}" \\
            ${args} \\
            -o ./
    fi

    if [[ " ${args} " != *" --keep_tmp "* ]]; then
        rm -rf "${prefix}/aux"
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p "${prefix}"
    touch "${prefix}/${prefix}.transcript_models.gtf"
    touch "${prefix}/${prefix}.gene_counts.tsv"
    """

    output:
    tuple val(meta), path("${meta.id}/*"), optional: true, emit: out
    tuple val(meta), path("${meta.id}"), emit: dir
    tuple val("${task.process}"), val("isoquant"), eval("isoquant --version | cut -d ' ' -f 2"), topic: versions, emit: versions
}
