a <- commandArgs(TRUE)
stopifnot(length(a)==3L)
root <- normalizePath(a[1]); prior <- normalizePath(a[2]); out <- a[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
load_table <- function(f) read.delim(f,stringsAsFactors=FALSE)
read_src <- function(sub,file) load_table(file.path(root,sub,file))
frozen <- load_table(file.path(prior,"G2_shared_definition_inputs.tsv"))
stopifnot(nrow(frozen)==808,length(unique(frozen$study))==17L,!anyDuplicated(frozen[c("study","feature")]))
groups <- c("v7r21_four_studies","v7r26_stage2_b1")
tables <- c("B1_four_pathways.tsv","stage2_pathways.tsv")
designs <- c("B1_four_studies.tsv","stage2_studies.tsv")
folds <- do.call(rbind,lapply(seq_along(groups),function(i) {
  x <- read_src(groups[i],tables[i])
  n <- read_src(groups[i],designs[i])
  paired <- if(i==1L) rep(FALSE,nrow(n)) else n$paired=="True"
  d <- data.frame(study=n$study,stage=i,design=ifelse(paired,"paired","independent groups"),cases=n$cases,controls=n$controls,
              protected_M=50L,df_original=pmin(n$cases,n$controls)-1L,df_proxy=c(12L,6L)[i],generator=if(i==1L)
                 ifelse(n$study %in% c("GSE69549","GSE120178"),"v7r20_frozen_audits/audit.py","v7r21_four_studies/audit.py")
                 else "v7r26_stage2_b1/audit_stage2.py")
  x <- x[is.finite(x$gap)&is.finite(x$t_low)&is.finite(x$t_high)&is.finite(x$DEE2)&is.finite(x$recount3),]
  x <- merge(x[c("study","hallmark","gap","t_low","t_high")],d,by="study")
  stopifnot(max(abs((x$t_low+x$t_high)/2-x$gap))<1e-12)
  x$t_crit <- qt(1-.05/(2*x$protected_M),x$df_original)
  x$se_recovered <- (x$t_high-x$t_low)/(2*x$t_crit)
  x$se_prior_proxy <- (x$t_high-x$t_low)/(2*qt(1-.05/(2*x$protected_M),x$df_proxy))
  x
}))
key <- function(study,feature) paste(study,feature,sep="\r")
k <- match(key(folds$study,folds$hallmark),key(frozen$study,frozen$feature))
stopifnot(length(k)==411L,!anyNA(k),!anyDuplicated(k),
          max(abs(folds$gap-frozen$gap[k]))<1e-12,max(abs(folds$se_prior_proxy-frozen$se_gap[k]))<1e-12)
updated <- frozen
updated$se_gap[k] <- folds$se_recovered
write_tsv <- function(x,name) write.table(x,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE)
write_tsv(folds,"SE_input_audit.tsv")
write_tsv(updated,"G2_study_specific_SE_inputs.tsv")
write_tsv(unique(folds[c("study","stage","design","cases","controls","protected_M","df_original","df_proxy","generator")]),"SE_study_register.tsv")
stopifnot(max(abs(updated$target_y-updated$source_x-updated$gap))<1e-10)
write_tsv(do.call(rbind,lapply(unique(updated$study),function(held){
  te <- updated[updated$study==held,]; tr <- updated[updated$study!=held,]
  data.frame(held_study=held,n_held_pathways=nrow(te),n_training_studies=length(unique(tr$study)),
   training_studies=paste(unique(tr$study),collapse=","), source_pair="DEE2-recount3",
   score_definition="shared", target="observed alternate-matrix score",eligibility="finite matched effects and gap on shared definition")
})),"G2_fold_register.tsv")
Sys.setenv(GB_G2_FROZEN_INPUTS=file.path(out,"G2_study_specific_SE_inputs.tsv"))
exec <- file.path(prior,"replay_empirical_and_historical.R")
status <- system2("Rscript",c("--vanilla",shQuote(exec),shQuote(out)))
stopifnot(status==0L)
p <- load_table(file.path(prior,"historical","G2_nested17_loso_coverage.tsv"))
c <- load_table(file.path(out,"G2_nested17_loso_coverage.tsv"))
v <- c("pooled_coverage","macro_study_coverage","worst_study_coverage","mean_halfwidth","mean_winkler_score")
stopifnot(identical(p$method,c$method))
delta <- cbind(method=p$method,setNames(p[v],paste0("proxy_",v)),setNames(c[v],paste0("study_df_",v)),setNames(c[v]-p[v],paste0("change_",v)))
stopifnot(all(c[v][p$method=="Empirical_AbsGap_Q95",]==p[v][p$method=="Empirical_AbsGap_Q95",]))
write_tsv(delta,"G2_SE_sensitivity.tsv")
print(delta)
