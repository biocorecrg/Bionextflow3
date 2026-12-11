# `de_analysis` Docker Container (`ghcr.io/biocorecrg/biocorecrg_deseq`)

This directory builds the `ghcr.io/biocorecrg/biocorecrg_deseq` container image used by the `DE_PCA` and `DESEQ2` modules across Biocore@CRG Nextflow and Fuet pipelines.

## Current image (`2.1.0` / `latest`)

* **Base image:** `bioconductor/bioconductor_docker:RELEASE_3_24` (R 4.6.x, Bioconductor 3.24)
* **DESeq2 version:** **`1.55.1`**, installed directly from upstream GitHub commit [`thelovelab/DESeq2@0bbdc83`](https://github.com/thelovelab/DESeq2/commit/0bbdc83)
* **Shrinkage packages included:** `apeglm`, `ashr`

### DESeq2 `#136` (`lfcShrink` outlier-replacement) fix

Starting with image tag **`2.1.0`**, this container includes the upstream fix for [`thelovelab/DESeq2#136`](https://github.com/thelovelab/DESeq2/issues/136) (commit [`0bbdc83`](https://github.com/thelovelab/DESeq2/commit/0bbdc83), DESeq2 `1.55.1`), where `lfcShrink(..., type = "apeglm" | "normal")` previously fit on original raw counts rather than the outlier-replaced counts (`assays(dds)[["replaceCounts"]]`) when `DESeq()` performed Cook's outlier replacement ($n \ge 7$ replicates per group), which could cause silent LFC sign flips relative to `results()`.

* The patched DESeq2 `1.55.1` adds the `useReplaced` argument to `lfcShrink()` (with a diagnostic message whenever `replaceCounts` is present and `useReplaced = FALSE`).
* When calling `lfcShrink(..., type = "apeglm")` or `type = "normal"` on cohorts with $\ge 7$ replicates per group, pass `useReplaced = TRUE` (or use `type = "ashr"`).
* Note: the built-in `DE_PCA` and `DESEQ2` pipeline modules only call `DESeq()` and `results()`, which already operate on the outlier-replaced fit.
