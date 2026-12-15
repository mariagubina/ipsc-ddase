#!/usr/bin/env bash
set -euo pipefail

# Check Python dependencies
python -c 'import pandas, numpy, yaml, pysam; print("Python dependencies OK")'

# Check command-line tools
for cmd in bcftools bgzip tabix bedtools plink2 Rscript; do
    command -v "$cmd"
done

# Check R packages and report session information
Rscript -e '
packages <- c("data.table", "yaml", "glmmTMB", "edgeR", "motifbreakR",
              "MotifDb", "BSgenome.Hsapiens.UCSC.hg19", "rtracklayer",
              "BiocParallel", "ggplot2", "DHARMa")
stopifnot(all(vapply(packages, requireNamespace, logical(1), quietly = TRUE)))
print(sessionInfo())
'