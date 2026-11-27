suppressPackageStartupMessages({library(ape);library(phylolm)})
root <- "/home/hjy/projects/colwellia_reconciliation/results/function_validation_20261020"
d <- read.delim(file.path(root,"results/master113_verified.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
tree <- read.tree(file.path(root,"input/species_tree.nwk"))
stopifnot(nrow(d)==113,setequal(d$accession,tree$tip.label))
features <- c("IBP_direct_PF11999","cyanophycin_pair","BtuD_selected_domain_supported","CntI_selected_domain_supported")
rows <- list()
set.seed(20261020)
for (g in c("all113",sort(unique(d$genus)))) {
 for (f in features) {
  for (mode in c("phylogeny","phylogeny_project","exclude_PRJNA420923")) {
   s <- if (g=="all113") d else d[d$genus==g,]
   s <- s[!is.na(s$seaice),]
   if(mode=="exclude_PRJNA420923") s<-s[s$bioproject!="PRJNA420923",]
   s$y <- s[[f]]
   result <- data.frame(genus=g,feature=f,model=mode,n=nrow(s),positive=sum(s$y),
      seaice=sum(s$seaice),beta=NA_real_,SE=NA_real_,OR=NA_real_,CI_low=NA_real_,CI_high=NA_real_,
      p=NA_real_,alpha=NA_real_,convergence="",warnings="",status="",stringsAsFactors=FALSE)
   if(nrow(s)<6 || length(unique(s$y))<2 || length(unique(s$seaice))<2) {
     result$status <- "INSUFFICIENT_VARIATION";rows[[length(rows)+1]]<-result;next
   }
   terms <- "seaice"
   if(g=="all113") terms<-c(terms,"factor(genus)")
   if(mode=="phylogeny_project") {
     if(length(unique(s$major_project))<2) {
       result$status<-"PROJECT_NOT_ESTIMABLE";rows[[length(rows)+1]]<-result;next
     }
     terms<-c(terms,"major_project")
   }
   formula <- as.formula(paste("y~",paste(terms,collapse="+")))
   X <- model.matrix(formula,s)
   if(qr(X)$rank<ncol(X) || nrow(s)<=ncol(X)+2) {
     result$status<-"COLLINEAR_HABITAT_PROJECT";rows[[length(rows)+1]]<-result;next
   }
   tr <- keep.tip(tree,s$accession)
   tr$edge.length[tr$edge.length<=0] <- 1e-8
   rownames(s)<-s$accession
   warnings<-character()
   fit<-tryCatch(withCallingHandlers(phyloglm(formula,data=s,phy=tr,method="logistic_MPLE",boot=0),
        warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e)e)
   result$warnings<-gsub("[\r\n\t]+"," ",paste(unique(warnings),collapse=" | "))
   if(inherits(fit,"error")) {
      result$status<-"MODEL_ERROR";result$warnings<-paste(result$warnings,conditionMessage(fit))
   } else {
      cc<-summary(fit)$coefficients
      result$beta<-cc["seaice",1];result$SE<-cc["seaice",2]
      result$OR<-exp(result$beta);result$CI_low<-exp(result$beta-1.96*result$SE);result$CI_high<-exp(result$beta+1.96*result$SE)
      result$p<-cc["seaice",ncol(cc)]
      result$alpha<-fit$alpha
      result$convergence<-paste(fit$convergence,collapse=";")
      result$status<-if(length(warnings)>0) "FIT_WITH_WARNINGS" else "FITTED"
      saveRDS(fit,file.path(root,"results",paste0("phyloglm_",g,"_",f,"_",mode,".rds")))
   }
   rows[[length(rows)+1]]<-result
  }
 }
}
out<-do.call(rbind,rows)
out$q_BH_within_model<-NA_real_
for(mode in unique(out$model)) {
 ix<-which(out$model==mode & is.finite(out$p))
 out$q_BH_within_model[ix]<-p.adjust(out$p[ix],method="BH")
}
write.table(out,file.path(root,"results/phylogenetic_seaice_association.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
capture.output(sessionInfo(),file=file.path(root,"logs/R_sessionInfo.txt"))
print(out[,c("genus","feature","model","n","OR","p","q_BH_within_model","status")],row.names=FALSE)
