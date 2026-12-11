process ISOQUANT_MERGE {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/../environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/isoquant:4.0.0--pyh106432d_0'
        : 'biocontainers/isoquant:4.0.0--pyh106432d_0'}"

    input:
    tuple val(meta), path(batch_dirs)

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"

    """
    mkdir -p "${prefix}"

    python3 - "${prefix}" "${args}" ${batch_dirs.collect { "\"${it}\"" }.join(' ')} << 'PYEOF'
import glob
import gzip
import os
import re
import shlex
import shutil
import sys
from collections import OrderedDict

from isoquant_lib.quantification.long_read_counter import (
    NormalizationMethod,
    convert_ungrouped_to_tpm,
)
from isoquant_lib.quantification.convert_grouped_counts import (
    GROUP_COUNT_CUTOFF,
    convert_profile_to_matrix,
    convert_profile_to_mtx,
    convert_to_matrix,
    convert_to_mtx,
)

sample_prefix = sys.argv[1]
raw_args = shlex.split(sys.argv[2])
batch_dirs = sys.argv[3:]
out_dir = sample_prefix


def natural_key(text: str):
    return [int(tok) if tok.isdigit() else tok.lower() for tok in re.split(r"(\\d+)", text)]


# Parse normalization_method and counts_format from IsoQuant args if provided
norm_name = "simple"
counts_formats = ["default"]
gzipped = True
i = 0
while i < len(raw_args):
    tok = raw_args[i]
    if tok == "--normalization_method" and i + 1 < len(raw_args):
        norm_name = raw_args[i + 1]
        i += 2
        continue
    if tok.startswith("--normalization_method="):
        norm_name = tok.split("=", 1)[1]
    elif tok == "--no_gzip":
        gzipped = False
    elif tok == "--counts_format":
        vals = []
        j = i + 1
        while j < len(raw_args) and not raw_args[j].startswith("-"):
            vals.append(raw_args[j])
            j += 1
        if vals:
            counts_formats = vals
        i = j
        continue
    i += 1

norm_method = NormalizationMethod.__dict__.get(norm_name, NormalizationMethod.simple)

# Sort batch directories naturally by batch suffix (e.g. chr1, chr2, ..., chr19, chrM, chrX, chrY)
sorted_batches = sorted(batch_dirs, key=lambda d: natural_key(os.path.basename(d.rstrip("/"))))

# Collect global unmapped count if recorded by preflight
global_unmapped = 0
for bdir in sorted_batches:
    um_file = os.path.join(bdir, ".unmapped_count")
    if os.path.exists(um_file):
        try:
            val = int(open(um_file).read().strip())
            global_unmapped = max(global_unmapped, val)
        except ValueError:
            pass

# Discover all output suffixes across non-empty batch directories
suffix_to_files = OrderedDict()
for bdir in sorted_batches:
    if os.path.exists(os.path.join(bdir, ".empty_batch")):
        continue
    bname = os.path.basename(bdir.rstrip("/"))
    prefix_dot = bname + "."
    for entry in sorted(os.listdir(bdir)):
        full_path = os.path.join(bdir, entry)
        if os.path.isdir(full_path) or entry.startswith("."):
            continue
        if not entry.startswith(prefix_dot):
            continue
        suffix = entry[len(prefix_dot):]
        suffix_to_files.setdefault(suffix, []).append((bname, full_path))

if not suffix_to_files:
    # Edge case: all batches were empty
    open(os.path.join(out_dir, f"{sample_prefix}.transcript_models.gtf"), "w").close()
    sys.exit(0)

FEATURE_COUNT_SUFFIXES = {
    "gene_counts.tsv",
    "transcript_counts.tsv",
    "discovered_transcript_counts.tsv",
    "discovered_gene_counts.tsv",
    "transcript_model_counts.tsv",
}


def open_maybe_gz(path: str, mode: str):
    if path.endswith(".gz"):
        return gzip.open(path, mode)
    return open(path, mode)


def merge_feature_counts(suffix: str, items: list):
    out_counts = os.path.join(out_dir, f"{sample_prefix}.{suffix}")
    ambiguous = 0
    no_feature = 0
    not_aligned = 0
    saw_not_aligned = False
    has_stats = False
    total_counts = 0.0

    with open(out_counts, "w") as out_fh:
        out_fh.write("feature_id\\tcount\\n")
        for _bname, fpath in items:
            with open(fpath, "r") as in_fh:
                for line in in_fh:
                    if line.startswith("feature_id\\t"):
                        continue
                    if line.startswith("__"):
                        has_stats = True
                        parts = line.rstrip("\\n").split("\\t")
                        if len(parts) >= 2:
                            key, val = parts[0], int(float(parts[1]))
                            if key == "__ambiguous":
                                ambiguous += val
                            elif key == "__no_feature":
                                no_feature += val
                            elif key == "__not_aligned":
                                saw_not_aligned = True
                                not_aligned = max(not_aligned, val)
                        continue
                    parts = line.rstrip("\\n").split("\\t")
                    if len(parts) >= 2:
                        total_counts += float(parts[1])
                    out_fh.write(line)

        if has_stats:
            out_fh.write(f"__ambiguous\\t{ambiguous}\\n")
            out_fh.write(f"__no_feature\\t{no_feature}\\n")
            if saw_not_aligned:
                out_fh.write(f"__not_aligned\\t{not_aligned}\\n")

    # Recompute global TPMs from merged counts
    if norm_method != NormalizationMethod.none:
        tpm_suffix = suffix[:-len("_counts.tsv")] + "_tpm.tsv"
        out_tpm = os.path.join(out_dir, f"{sample_prefix}.{tpm_suffix}")
        reads_for_tpm = int(round(total_counts)) + ambiguous + no_feature
        if total_counts > 0:
            convert_ungrouped_to_tpm(out_counts, out_tpm, norm_method, reads_for_tpm)
        else:
            with open(out_tpm, "w") as tfh:
                tfh.write("feature_id\\tTPM\\n")


def merge_hash_header_files(suffix: str, items: list, extra_col_header: bool):
    out_path = os.path.join(out_dir, f"{sample_prefix}.{suffix}")
    wrote_header = False
    with open_maybe_gz(out_path, "wt") as out_fh:
        for bname, fpath in items:
            with open_maybe_gz(fpath, "rt") as in_fh:
                skipped_col_header = False
                saw_hash = False
                for line in in_fh:
                    if line.startswith("#"):
                        saw_hash = True
                        if not wrote_header:
                            out_fh.write(line.replace(bname, sample_prefix))
                        continue
                    if extra_col_header and not skipped_col_header:
                        skipped_col_header = True
                        if not wrote_header:
                            out_fh.write(line)
                            wrote_header = True
                        continue
                    wrote_header = True
                    out_fh.write(line)
                if not extra_col_header and saw_hash and not wrote_header:
                    wrote_header = True


for suffix, items in suffix_to_files.items():
    # Per-chromosome TPMs and pre-converted grouped matrices/MTX are recomputed globally
    if suffix.endswith("_tpm.tsv") or suffix.endswith("_tpm.tsv.gz"):
        continue
    if "_grouped" in suffix and not suffix.endswith("_counts.linear.tsv"):
        continue

    if suffix in FEATURE_COUNT_SUFFIXES:
        merge_feature_counts(suffix, items)
    elif suffix.endswith("_counts.linear.tsv"):
        merge_hash_header_files(suffix, items, extra_col_header=True)
        linear_path = os.path.join(out_dir, f"{sample_prefix}.{suffix}")
        base_stem = suffix[:-len("_counts.linear.tsv")]
        counts_prefix = os.path.join(out_dir, f"{sample_prefix}.{base_stem}_counts")
        tpm_prefix = os.path.join(out_dir, f"{sample_prefix}.{base_stem}_tpm")
        is_profile = any(k in base_stem for k in ("exon", "splice_junction", "intron"))
        ftype = "exon" if "exon" in base_stem else ("intron" if "intron" in base_stem or "junction" in base_stem else ("gene" if "gene" in base_stem else "transcript"))
        fmt_set = set(counts_formats)
        if "matrix" in fmt_set or "default" in fmt_set:
            max_g = GROUP_COUNT_CUTOFF if ("default" in fmt_set and "matrix" not in fmt_set) else 0
            if is_profile:
                convert_profile_to_matrix(linear_path, counts_prefix, gzipped=gzipped, feature_type=ftype)
            else:
                ng = convert_to_matrix(linear_path, counts_prefix, gzipped=gzipped, feature_type=ftype, max_groups=max_g)
                if norm_method != NormalizationMethod.none:
                    convert_to_matrix(linear_path, tpm_prefix, gzipped=gzipped, feature_type=ftype, convert_to_tpm=True, max_groups=max_g)
                if "default" in fmt_set and ng > GROUP_COUNT_CUTOFF:
                    convert_to_mtx(linear_path, counts_prefix, gzipped=gzipped)
                    if norm_method != NormalizationMethod.none:
                        convert_to_mtx(linear_path, tpm_prefix, gzipped=gzipped, convert_to_tpm=True)
        if "mtx" in fmt_set:
            if is_profile:
                convert_profile_to_mtx(linear_path, counts_prefix, gzipped=gzipped)
            else:
                convert_to_mtx(linear_path, counts_prefix, gzipped=gzipped)
                if norm_method != NormalizationMethod.none:
                    convert_to_mtx(linear_path, tpm_prefix, gzipped=gzipped, convert_to_tpm=True)
    elif suffix.endswith(".gtf") or suffix.endswith(".gtf.gz") or suffix.endswith(".bed") or suffix.endswith(".bed.gz"):
        merge_hash_header_files(suffix, items, extra_col_header=False)
    elif suffix.endswith(".tsv") or suffix.endswith(".tsv.gz"):
        merge_hash_header_files(suffix, items, extra_col_header=True)
    elif suffix.endswith(".allinfo") or suffix.endswith(".allinfo.gz"):
        merge_hash_header_files(suffix, items, extra_col_header=False)
    else:
        # Fallback: copy from first batch if single file
        shutil.copy2(items[0][1], os.path.join(out_dir, f"{sample_prefix}.{suffix}"))
PYEOF
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p "${prefix}"
    touch "${prefix}/${prefix}.transcript_models.gtf"
    touch "${prefix}/${prefix}.gene_counts.tsv"
    touch "${prefix}/${prefix}.gene_tpm.tsv"
    """

    output:
    tuple val(meta), path("${meta.id}/*"), emit: out
    tuple val("${task.process}"), val("isoquant"), eval("isoquant --version | cut -d ' ' -f 2"), topic: versions, emit: versions
}
