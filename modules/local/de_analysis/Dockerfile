# This builds ghcr.io/biocorecrg/biocorecrg_deseq
FROM bioconductor/bioconductor_docker:RELEASE_3_24

LABEL org.opencontainers.image.authors="Luca Cozzuto <lucacozzuto@gmail.com>"

RUN Rscript -e "options(timeout = 300); BiocManager::install(c('GenomicRanges', 'SummarizedExperiment', 'annotate', 'genefilter', 'geneplotter', 'DESeq2', 'apeglm', 'ashr', 'tximport', 'pheatmap', 'GEOquery', 'Biobase', 'affy', 'limma', 'ggplot2', 'ggdendro', 'ggrepel', 'AnnotationDbi', 'hgu133plus2.db', 'hexbin', 'dendextend', 'sva', 'EnhancedVolcano'), ask=FALSE, update=FALSE)"

RUN Rscript -e "options(timeout = 300); install.packages(c('openxlsx', 'argparse', 'tidyr', 'tidyverse', 'yaml', 'remotes', 'Rcpp', 'RcppArmadillo'), Ncpus=4)"

# Install DESeq2 1.55.1 (commit 0bbdc83) fixing thelovelab/DESeq2#136:
# lfcShrink() (apeglm/normal) reading original counts instead of outlier-replaced counts (adds useReplaced)
RUN Rscript -e "options(timeout = 300); remotes::install_github('thelovelab/DESeq2', ref = '0bbdc83', upgrade = 'never', dependencies = FALSE)"

COPY modules/local/de_analysis/resources/usr/bin/functions.R /functions.R

RUN Rscript -e "pkgs <- c('argparse', 'stringr', 'DESeq2', 'apeglm', 'ashr', 'tximport', 'pheatmap', 'yaml', 'tidyverse', 'dplyr', 'tidyr', 'ggrepel', 'sva', 'openxlsx', 'EnhancedVolcano'); for (p in pkgs) library(p, character.only = TRUE); stopifnot(packageVersion('DESeq2') >= '1.55.1'); stopifnot('useReplaced' %in% names(formals(DESeq2::lfcShrink))); stopifnot(exists('ComBat_seq', where = asNamespace('sva'))); source('/functions.R'); cat('All required R packages (DESeq2', as.character(packageVersion('DESeq2')), 'with useReplaced fix) and /functions.R verified.\n')"
