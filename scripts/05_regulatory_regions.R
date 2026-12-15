# Harmonize the external ATAC annotation. Never assume a BED genome build.
source('scripts/common.R')
suppressPackageStartupMessages({library(GenomicRanges); library(rtracklayer); library(GenomeInfoDb)})
build <- cfg$atac_build
if (!build %in% c('GRCh37','GRCh38')) stop('Set atac_build in config.yml after verifying the source genome build.')
peaks <- import(cfg$atac, format='BED')
seqlevelsStyle(peaks) <- 'UCSC'
if (build == 'GRCh38') {
  # Retain only uniquely lifted ranges to avoid assigning uncertain regulatory peaks.
  chain <- import.chain(cfg$chain)
  lifted <- liftOver(peaks, chain)
  n <- lengths(lifted)

  cat("Input peaks:", length(peaks), "\n")
  cat("Unmapped peaks:", sum(n == 0), "\n")
  cat("Uniquely mapped peaks:", sum(n == 1), "\n")
  cat("Multiple mappings:", sum(n > 1), "\n")
  cat("Unique mapping rate:", 100 * mean(n == 1), "%\n")

  peaks <- unlist(lifted[n == 1], use.names=FALSE)
}
peaks <- reduce(keepStandardChromosomes(peaks, pruning.mode='coarse'))
peaks <- peaks[as.character(seqnames(peaks)) %in% paste0('chr',1:22)]
if (!length(peaks)) stop('No valid ATAC peaks')
# Export BED: starts are 0-based, ends are exclusive. GTF/VCF use 1-based positions.
export(peaks,'intermediate/atac_hg19.bed',format='BED')
