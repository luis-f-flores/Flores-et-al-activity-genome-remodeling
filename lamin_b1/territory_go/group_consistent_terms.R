#!/usr/bin/env Rscript
options(stringsAsFactors = FALSE)
suppressPackageStartupMessages(library(clusterProfiler))
suppressPackageStartupMessages(library(GOSemSim))
stopifnot(as.character(packageVersion('clusterProfiler')) == '4.6.2',
          as.character(packageVersion('GOSemSim')) == '2.24.0')
root <- commandArgs(TRUE)[1]
x <- read.delim(file.path(root, 'tables/term_consistency.tsv'), check.names = FALSE)
x <- x[x$ontology == 'CC' & x$significant_selections == x$selections, ]
stopifnot(all(x$max_BH <= 0.05), !anyDuplicated(x[c('contrast','direction','ID')]))
sem <- godata(ont = 'CC')
out <- list()
for (con in c('Bic_vs_TTX','Bic_Nimo_vs_TTX','Bic_Nimo_vs_Bic')) {
  for (direction in c('gained','lost')) {
    z <- x[x$contrast == con & x$direction == direction, ]
    z <- z[order(z$max_BH, z$ID), ]
    # Apply the established Wang grouping to terms passing every selection.
    # Rank representatives by their largest original pair-specific BH value.
    sp <- if (nrow(z) > 1) clusterProfiler:::simplify_internal(
      res=z, cutoff=0.7, by='max_BH', select_fun=min,
      measure='Wang', ontology='CC', semData=sem) else z
    sp <- sp[order(sp$max_BH, sp$ID), ]
    z$retained_after_consistent_grouping <- z$ID %in% sp$ID
    z$grouped_rank <- match(z$ID, sp$ID)
    z$selected_for_figure <- !is.na(z$grouped_rank) & z$grouped_rank <= 5
    out[[paste(con,direction)]] <- z
    cat(con,direction,'consistent',nrow(z),'grouped',nrow(sp),'displayed',min(nrow(sp),5),'\n')
    print(sp[seq_len(min(nrow(sp),5)),c('ID','Description','max_BH')], row.names=FALSE)
  }
}
all <- do.call(rbind,out)
write.table(all,file.path(root,'tables/GO_CC_consistent_terms.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(all[all$selected_for_figure,],file.path(root,'tables/GO_CC_selected.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
