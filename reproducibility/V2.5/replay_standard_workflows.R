#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table); library(DESeq2); library(edgeR); library(limma); library(fgsea); library(BiocParallel)})
a <- commandArgs(TRUE)
stopifnot(length(a)==2L)
root <- normalizePath(a[1],mustWork=TRUE)
out <- normalizePath(a[2],mustWork=TRUE)
old <- file.path(root,"05_results/matuncert_v1/validation_results")
if (!dir.exists(old)) old <- root
audit <- file.path(root,"05_results/v7r14_ad_uc")
mapped <- file.path(root,"05_results/v7r12_a1_audit/mapping.tsv")
sets <- file.path(audit,"sets.tsv")
if (!file.exists(sets)) sets <- file.path(root,"sets.tsv")
if (!file.exists(mapped)) mapped <- file.path(root,"mapping.tsv")
prj <- c(GSE109142="SRP129004",GSE95587="SRP100948")
raw <- c(GSE109142=file.path(audit,"cross_tissue_SRP129004.G026.gz"),
         GSE95587=file.path(root,"03_resource_masks/recount3_SRP100948_GSE95587_gene_sums_G026.gz"))
for (k in names(prj)) {
  if (!file.exists(raw[k])) {
    sp <- unname(prj[k])
    raw[k] <- file.path(root,paste0(sp,".G026.gz"))
    if (!file.exists(raw[k])) {
      url <- sprintf("https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/gene_sums/%s/%s/sra.gene_sums.%s.G026.gz",substring(sp,nchar(sp)-1),sp,sp)
      download.file(url,raw[k],mode="wb",quiet=TRUE)
    }
  }
}
map <- fread(mapped,colClasses="character")
map <- unique(map[status=="unique",.(source_id,entrez_id)])
stopifnot(!anyDuplicated(map$source_id),!anyNA(map$entrez_id))
setdf <- fread(sets)
if ("mapping_status" %in% names(setdf)) setdf <- setdf[mapping_status=="unique"]
paths <- lapply(split(as.character(setdf$entrez_id),setdf$gene_set),unique)
write <- function(x,n) fwrite(x,file.path(out,n),sep="\t",quote=FALSE,na="NA")
hash <- function(p) sub(" .*","",system2("sha256sum",shQuote(p),stdout=TRUE))
registries <- list()
summary <- function(study,method,ids,x,y,pa,pb,cut,alpha=.05) {
  pair <- is.finite(x) & is.finite(y)
  eligible <- pair & is.finite(pa) & is.finite(pb)
  sa <- eligible & abs(x)>=cut & pa<alpha
  sb <- eligible & abs(y)>=cut & pb<alpha
  same <- sign(x)==sign(y)
  d <- data.table(study,method,feature=ids,A=x,B=y,adjusted_P_A=pa,adjusted_P_B=pb,
      delta_B_minus_A=y-x,direction_agrees=same,eligible_for_joint_threshold=eligible,selected_A=sa,selected_B=sb)
  n_union <- sum(sa|sb); n_int <- sum(sa&sb)
  s <- data.table(study,method,n_features=length(x),n_effect_pairs=sum(pair),n_joint_adjusted=sum(eligible),
      n_A=sum(sa),n_B=sum(sb),n_intersection=n_int,n_union=n_union,
      jaccard=if(n_union) n_int/n_union else NA_real_,
      agreeing_all=sum(same[pair]),agreeing_A=sum(same[sa]),agreeing_intersection=sum(same[sa&sb]),agreeing_union=sum(same[sa|sb]),
      RMS=sqrt(mean((y[pair]-x[pair])^2)))
  list(data=d,summary=s)
}
make_fit <- function(x,coldata) {
  ctl <- DESeqDataSetFromMatrix(x,coldata,~group)
  dds <- DESeq(ctl,quiet=TRUE,parallel=FALSE)
  d <- as.data.frame(results(dds,contrast=c("group","case","reference"),alpha=.05,independentFiltering=FALSE))
  design <- model.matrix(~group,coldata)
  dv <- voom(calcNormFactors(DGEList(x),method="TMM"),design,plot=FALSE)
  v <- topTable(eBayes(lmFit(dv,design)),coef="groupcase",number=Inf,sort.by="none")
  stat <- setNames(v$t,rownames(v))
  set.seed(20261204)
  g <- fgseaMultilevel(paths,stat,minSize=15,maxSize=500,eps=1e-10,BPPARAM=SerialParam())
  list(d=d,v=v,g=g,deseq_factors=sizeFactors(dds),voom_factors=dv$targets$norm.factors)
}
for (g in names(prj)) {
  project <- unname(prj[g])
  qpath <- file.path(out,paste0(project,".recount_qc.MD.gz"))
  if (!file.exists(qpath)) {
    src <- sprintf("https://recount-opendata.s3.amazonaws.com/recount3/release/human/data_sources/sra/metadata/%s/%s/sra.recount_qc.%s.MD.gz",substring(project,nchar(project)-1),project,project)
    download.file(src,qpath,mode="wb",quiet=TRUE)
  }
  mp <- file.path(old,paste0(g,"_meta.tsv"))
  ap <- file.path(old,paste0(g,"_DEE2_counts.tsv.gz"))
  meta <- fread(mp,colClasses="character")
  q <- fread(qpath,select=c("external_id","star.average_mapped_length"))
  stopifnot(!anyDuplicated(q$external_id),!anyDuplicated(meta$GSM),!anyDuplicated(meta$SRR),
       !anyDuplicated(meta$donor),all(meta$group %in% c("reference","case")))
  meta[, mapped_fragment_length := q$star.average_mapped_length[match(SRR,q$external_id)]]
  stopifnot(all(is.finite(meta$mapped_fragment_length)),all(meta$mapped_fragment_length>0))
  xdt <- fread(ap)
  first <- names(xdt)[1]
  ids <- as.character(xdt[[first]])
  stopifnot(!anyDuplicated(ids),all(meta$GSM %in% names(xdt)))
  runs <- meta$SRR
  rr <- fread(raw[g],skip="gene_id",select=c("gene_id",runs))
  ref_id <- map$entrez_id[match(sub("\\.[0-9]+$","",rr$gene_id),map$source_id)]
  if (sum(!is.na(ref_id)) < 10000L) ref_id <- map$entrez_id[match(rr$gene_id,map$source_id)]
  stopifnot(sum(!is.na(ref_id))>10000)
  # Sum uniquely mapped Ensembl rows by Entrez in linear coverage units, then divide by the per-run aligned length and round.
  raw_mat <- as.matrix(rr[,..runs])
  valid_gene <- !is.na(ref_id)
  cov <- rowsum(raw_mat[valid_gene,,drop=FALSE],ref_id[valid_gene],reorder=FALSE)
  intersected <- intersect(ids,rownames(cov))
  mat_A <- as.matrix(xdt[match(intersected,ids),meta$GSM,with=FALSE])
  mat_B <- round(sweep(cov[intersected,,drop=FALSE],2L,meta$mapped_fragment_length,"/"))
  stopifnot(all(mat_A>=0),all(mat_B>=0),all(mat_A==round(mat_A)),length(intersected)>15000)
  colnames(mat_B) <- meta$GSM
  rownames(mat_A) <- intersected
  keep <- rowSums(mat_A>=10)>=5 & rowSums(mat_B>=10)>=5
  write(data.table(study=g,Entrez=intersected,passed_joint_expression_filter=keep),
        paste0(g,"_Gene_Domain.tsv.gz"))
  aa <- mat_A[keep,,drop=FALSE]; bb <- mat_B[keep,,drop=FALSE]
  coldata <- data.frame(row.names=meta$GSM,group=factor(meta$group,levels=c("reference","case")))
  cat(g,"matched",ncol(aa),table(coldata$group),"domain",length(intersected),"tested",nrow(aa),"mapped length",range(meta$mapped_fragment_length),"\n")
  flush.console()
  A <- make_fit(aa,coldata); B <- make_fit(bb,coldata)
  keys <- rownames(aa)
  method1 <- summary(g,"DESeq2",keys,A$d[keys,"log2FoldChange"],B$d[keys,"log2FoldChange"],
                     A$d[keys,"padj"],B$d[keys,"padj"],log2(1.5))
  method2 <- summary(g,"limma-voom",keys,A$v[keys,"logFC"],B$v[keys,"logFC"],
                     A$v[keys,"adj.P.Val"],B$v[keys,"adj.P.Val"],log2(1.5))
  gg <- merge(A$g[,.(pathway,NES,padj)],B$g[,.(pathway,NES,padj)],by="pathway",suffixes=c("_A","_B"))
  method3 <- summary(g,"fgsea",gg$pathway,gg$NES_A,gg$NES_B,gg$padj_A,gg$padj_B,0)
  write(rbindlist(lapply(list(method1,method2,method3), function(x)x$data)),paste0(g,"_Workflow_Effects.tsv.gz"))
  write(rbindlist(lapply(list(method1,method2,method3), function(x)x$summary)),paste0(g,"_Workflow_Summary.tsv"))
  meta[, ':='(study=g,project=project,DESeq2_size_factor_A=A$deseq_factors,DESeq2_size_factor_B=B$deseq_factors,
              voom_TMM_factor_A=A$voom_factors,voom_TMM_factor_B=B$voom_factors)]
  write(meta,paste0(g,"_Workflow_Libraries.tsv"))
  registries[[g]] <- data.table(study=g,project=project,role=c("matched_DEE2_STAR_counts","recount3_G026_coverage","recount3_run_QC",
       "matched_libraries","unique_gene_mapping","Hallmark_set_membership"),
       file=basename(c(ap,raw[g],qpath,mp,mapped,sets)),sha256=vapply(c(ap,raw[g],qpath,mp,mapped,sets),hash,character(1)))
}
write(rbindlist(registries),"Workflow_Input_SHA256.tsv")
writeLines(capture.output(sessionInfo()),file.path(out,"Workflow_R_session.txt"))

