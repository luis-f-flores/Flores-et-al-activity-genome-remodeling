#!/usr/bin/env Rscript
options(stringsAsFactors=FALSE,warn=1)
Sys.setenv(LANGUAGE='en',TZ='UTC',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
set.seed(47)
suppressPackageStartupMessages({library(clusterProfiler);library(org.Mm.eg.db);library(GO.db);library(AnnotationDbi);library(jsonlite);library(digest)})
stopifnot(as.character(packageVersion('clusterProfiler'))=='4.6.2',as.character(packageVersion('org.Mm.eg.db'))=='3.16.0',as.character(packageVersion('GO.db'))=='3.16.0')
root<-commandArgs(TRUE)[1]
wt<-function(x,n)write.table(x,file.path(root,n),sep='\t',quote=FALSE,row.names=FALSE,na='NA')
bg<-read.delim(file.path(root,'inputs/background.tsv'),check.names=FALSE,quote='',colClasses=c(Entrez='character'))
sets<-read.delim(file.path(root,'inputs/sets.tsv'),check.names=FALSE,quote='')
sets$balanced<-tolower(as.character(sets$balanced))=='true'
fg<-read.delim(file.path(root,'inputs/foregrounds.tsv'),check.names=FALSE,quote='',colClasses=c(Entrez='character'))
valid<-bg[bg$mapping_status=='mapped_one_to_one',]
B<-valid$Entrez
stopifnot(length(B)==8462L,!anyDuplicated(B),!anyDuplicated(valid$gene_id))
mm<-AnnotationDbi::select(org.Mm.eg.db,keys=bg$gene_id,keytype='ENSEMBL',columns='ENTREZID')
mm<-unique(mm[!is.na(mm$ENTREZID),]);mm$ENTREZID<-as.character(mm$ENTREZID)
for(i in seq_len(nrow(valid))) stopifnot(identical(sort(unique(mm$ENTREZID[mm$ENSEMBL==valid$gene_id[i]])),valid$Entrez[i]))
go<-AnnotationDbi::select(org.Mm.eg.db,keys=B,keytype='ENTREZID',columns=c('GOALL','ONTOLOGYALL'))
go<-unique(go[!is.na(go$GOALL)&go$ONTOLOGYALL %in% c('BP','CC'),c('ENTREZID','GOALL','ONTOLOGYALL')]);names(go)<-c('Entrez','GO_ID','ontology')
go$Entrez<-as.character(go$Entrez)
terms<-AnnotationDbi::Term(GO.db::GOTERM);ont<-AnnotationDbi::Ontology(GO.db::GOTERM)
go<-go[go$GO_ID %in% names(ont),];stopifnot(all(go$ontology==unname(ont[go$GO_ID])))
frozen<-read.delim(file.path(root,'inputs/frozen_gene_GO.tsv'),colClasses=c(Entrez='character'),quote='')
stopifnot(setequal(paste(go$Entrez,go$GO_ID,go$ontology),paste(frozen$Entrez,frozen$GO_ID,frozen$ontology)))
wt(go,'tables/GO_annotations.tsv')
allresults<-list();summaries<-list();termfamilies<-list();objects<-list();simplified<-list()
invisible(clusterProfiler:::get_GO_data(org.Mm.eg.db,'ALL','ENTREZID'))
for(ontology in c('BP','CC')) {
 anno<-go[go$ontology==ontology,];ba<-intersect(B,unique(anno$Entrez))
 term_genes<-split(anno$Entrez,anno$GO_ID);K<-vapply(term_genes,function(x)length(unique(x)),integer(1))
 term_genes<-term_genes[K>=10 & K<=500];K<-K[names(term_genes)]
 family<-data.frame(ID=names(term_genes),Description=unname(terms[names(term_genes)]),ontology=ontology,K=as.integer(K),N=length(ba))
 stopifnot(!anyNA(family$Description));termfamilies[[ontology]]<-family
 for(i in seq_len(nrow(sets))) {
  s<-sets[i,];g<-fg[fg$set_id==s$set_id & fg$mapping_status=='mapped_one_to_one',];F<-g$Entrez
  stopifnot(!anyDuplicated(F),all(F %in% B));fa<-intersect(F,ba)
  er<-if(length(fa))enrichGO(gene=F,universe=B,OrgDb=org.Mm.eg.db,keyType='ENTREZID',ont=ontology,pAdjustMethod='BH',pvalueCutoff=.05,qvalueCutoff=.05,minGSSize=10,maxGSSize=500) else NULL
  z<-family;z$n<-length(fa);hits<-lapply(term_genes,intersect,y=fa);z$k<-vapply(hits,length,integer(1))
  z$pvalue<-phyper(z$k-1,z$K,z$N-z$K,z$n,lower.tail=FALSE)
  z$p.adjust<-1;z$qvalue<-NA_real_;z$tested_by_clusterProfiler<-FALSE;z$passes_original_cutoffs<-FALSE;z$retained_after_simplify<-FALSE
  key<-paste(s$set_id,ontology,sep='__')
  if(!is.null(er) && nrow(er@result)) {
   stopifnot(setequal(er@universe,ba));r<-er@result;j<-match(r$ID,z$ID);stopifnot(!anyNA(j))
   stopifnot(max(abs(r$pvalue-z$pvalue[j]))<1e-12)
   stopifnot(setequal(r$ID,z$ID[z$k>0]))
   z$p.adjust[j]<-r$p.adjust;z$qvalue[j]<-r$qvalue;z$tested_by_clusterProfiler[j]<-TRUE
   sig<-as.data.frame(er);z$passes_original_cutoffs<-z$ID %in% sig$ID
   sp<-if(nrow(sig)>1)simplify(er,cutoff=.7,by='p.adjust',select_fun=min)else er
   spdf<-as.data.frame(sp);z$retained_after_simplify<-z$ID %in% spdf$ID
   objects[[key]]<-er;simplified[[key]]<-sp
  }
  z$BH_fixed_term_family<-p.adjust(z$pvalue,'BH')
  z$expected<-z$n*z$K/z$N;z$fold_enrichment<-if(length(fa)>0)z$k/z$expected else NA_real_
  z$significant_BH<-z$p.adjust<=.05;z$significant_fixed_family<-z$BH_fixed_term_family<=.05
  z$hit_gene_ids<-vapply(hits,function(ids)paste(sort(valid$gene_id[match(ids,valid$Entrez)]),collapse=';'),character(1))
  z$hit_genes<-vapply(hits,function(ids)paste(sort(valid$gene_name[match(ids,valid$Entrez)]),collapse=';'),character(1))
  z$hit_regions<-vapply(hits,function(ids)length(unique(g$region_id[match(ids,g$Entrez)])),integer(1))
  for(name in c('set_id','contrast','selection','balanced','direction','reference_libraries','target_libraries'))z[[name]]<-s[[name]]
  allresults[[key]]<-z
  summaries[[key]]<-data.frame(set_id=s$set_id,contrast=s$contrast,selection=s$selection,balanced=s$balanced,direction=s$direction,ontology=ontology,genes=s$genes,mapped_genes=length(F),annotated_genes=length(fa),background_mapped=length(B),background_annotated=length(ba),fixed_terms=nrow(family),tested_terms=sum(z$tested_by_clusterProfiler),significant_BH=sum(z$significant_BH),significant_fixed_family=sum(z$significant_fixed_family),passes_original_cutoffs=sum(z$passes_original_cutoffs),simplified_terms=sum(z$retained_after_simplify))
  wt(do.call(rbind,summaries),'tables/GO_progress_summary.tsv')
  cat(key,'genes',length(fa),'of',length(ba),'original-cutoff terms',sum(z$passes_original_cutoffs),'simplified',sum(z$retained_after_simplify),'\n');flush.console()
 }
}
full<-do.call(rbind,allresults);rownames(full)<-NULL
wt(full,'tables/GO_all_terms.tsv');wt(full[full$passes_original_cutoffs,],'tables/GO_significant.tsv');wt(full[full$retained_after_simplify,],'tables/GO_simplified.tsv');wt(do.call(rbind,summaries),'tables/GO_summary.tsv');wt(do.call(rbind,termfamilies),'tables/GO_fixed_term_families.tsv')
saveRDS(list(unsimplified=objects,simplified=simplified),file.path(root,'tables/GO_objects.rds'))
writeLines(capture.output(sessionInfo()),file.path(root,'logs/R_session.txt'))
stamp<-function(p)list(path=p,bytes=unname(file.info(p)$size),sha256=digest(file=p,algo='sha256'))
packages<-c('clusterProfiler','org.Mm.eg.db','GO.db','AnnotationDbi','DOSE','GOSemSim','qvalue')
receipt<-list(status='GO_complete',R=R.version.string,packages=setNames(lapply(packages,function(x)as.character(packageVersion(x))),packages),annotation_hashes=lapply(c(AnnotationDbi::dbfile(org.Mm.eg.db),AnnotationDbi::dbfile(GO.db)),stamp),checks=list(frozen_gene_mapping_reproduced=TRUE,frozen_GO_annotation_reproduced=TRUE,clusterProfiler_hypergeometric_reproduced=TRUE,fixed_background=TRUE),settings=list(ontology=c('BP','CC'),minGSSize=10,maxGSSize=500,pvalueCutoff=.05,qvalueCutoff=.05,simplify=list(cutoff=.7,by='p.adjust',select_fun='min'),primary_correction='Established enrichGO/as.data.frame cutoffs, followed by original simplify; consistency counts term significance before simplification',additional_correction='Fixed-term-family BH retained as internal diagnostic only, not used to select or label primary findings',background='8725 fixed TSS-linked B1 GO genes,8462 one-to-one mapped; each ontology uses its fixed annotated subset'))
write_json(receipt,file.path(root,'qc/GO_receipt.json'),pretty=TRUE,auto_unbox=TRUE,na='null')
cat('COMPLETE',nrow(full),'term rows\n')
