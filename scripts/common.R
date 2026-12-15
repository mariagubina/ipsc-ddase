# Shared configuration and safe table helpers. Run R scripts from project root.
suppressPackageStartupMessages(library(data.table))
cfg <- yaml::read_yaml('config.yml')
q <- cfg$qc
for (d in c('intermediate','results/qc','results/models','results/figures','logs')) dir.create(d,recursive=TRUE,showWarnings=FALSE)
read_tsv <- function(path) fread(path, sep='\t', na.strings=c('NA',''), check.names=FALSE)
write_tsv <- function(x,path) {tmp <- paste0(path,'.tmp'); fwrite(x,tmp,sep='\t',na='NA'); if (!file.rename(tmp,path)) stop('Cannot write ',path)}
assert_cols <- function(d,cols) if (!all(cols %in% names(d))) stop('Missing columns: ',paste(setdiff(cols,names(d)),collapse=', '))
