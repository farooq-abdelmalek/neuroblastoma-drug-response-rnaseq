# Phase 9. Two isolated package environments exchange plain numeric arrays.
options(stringsAsFactors=FALSE, digits=15, contrasts=c("contr.treatment","contr.poly"))
set.seed(104526)
write_tab <- function(d,path) write.table(d,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
coef_names <- c("Intercept","lane_2_vs_1","time_24_vs_4","drug_HCI2509_vs_DMSO",
                "time24.drugHCI2509")
weights_de <- rbind(interaction=c(0,0,0,0,1),h4=c(0,0,0,1,0),h24=c(0,0,0,1,1))

audit_design <- function(s) {
    x <- model.matrix(~lane+time*drug,s)
    stopifnot(nrow(x)==16,qr(x)$rank==5,nrow(x)-ncol(x)==11,!anyDuplicated(rownames(x)),
              identical(colnames(x),c("(Intercept)","lane2","time24","drugHCI2509","time24:drugHCI2509")),
              all(table(s$lane,s$time,s$drug)==2))
    for (l in 1:2) {
        effect <- function(h) {
            k <- s$lane==l & s$time==h
            colMeans(x[k & s$drug=="HCI2509",])-colMeans(x[k & s$drug=="DMSO",])
        }
        stopifnot(all(effect(4)==weights_de["h4",]),all(effect(24)==weights_de["h24",]),
                  all(effect(24)-effect(4)==weights_de["interaction",]))
    }
    x
}

pooled <- function(p4,p24) {
    stopifnot(length(p4)==length(p24))
    raw <- c(p4,p24)
    ok <- is.finite(raw)
    stopifnot(all(is.na(raw[!ok])),all(raw[ok]>=0 & raw[ok]<=1))
    out <- rep(NA_real_,length(raw))
    out[ok] <- p.adjust(raw[ok],"BH",n=length(raw))
    matrix(out,ncol=2)
}

zero_flags <- function(y,s) {
    empty <- function(h,d) rowSums(y[,s$time==h & s$drug==d,drop=FALSE])==0
    data.frame(zero_4_vehicle=empty(4,"DMSO"),zero_4_drug=empty(4,"HCI2509"),
               zero_24_vehicle=empty(24,"DMSO"),zero_24_drug=empty(24,"HCI2509"))
}

effect_table <- function(res,adjusted,informative) {
    b <- res$log2FoldChange
    se <- res$lfcSE
    width <- qnorm(.975)*se
    p <- res$pvalue
    status <- ifelse(is.na(p),"no_wald_p",ifelse(is.na(adjusted),"filtered","tested"))
    data.frame(log2FC=b,se=se,lo95=b-width,hi95=b+width,stat=res$stat,p=p,
               padj=adjusted,status=status,informative=informative,
               discovery=ifelse(is.na(adjusted),NA,adjusted<=.05))
}

synthetic_dds <- function(s) {
    n <- 1200L
    mu <- exp(runif(n,log(40),log(1500)))
    y <- matrix(rnbinom(n*16,mu=mu,size=1/(.06+5/mu)),n,
                dimnames=list(paste0("fixture",seq_len(n)),rownames(s)))
    # Different late response, unchanged ratio, weaker repression.
    k <- 1L+(s$drug=="HCI2509")+2L*(s$time=="24")
    y[4:103,k==4] <- 3L*y[4:103,k==4]
    y[104:203,k==2] <- 3L*y[104:203,k==2]
    y[1:3,] <- rbind(c(200,200,200,800)[k],c(200,400,200,400)[k],c(400,100,400,200)[k])
    d <- DESeqDataSetFromMatrix(y,s,~lane+time*drug)
    normalizationFactors(d) <- matrix(1,n,16,dimnames=dimnames(y))
    d
}

fit_stage <- function(test) {
    suppressPackageStartupMessages(library(DESeq2))
    stopifnot(as.character(packageVersion("DESeq2"))=="1.50.2")
    source("gene_qc.R",local=TRUE)
    s <- study_samples("primary_qc.tsv")
    x <- audit_design(s)
    d <- if (test) synthetic_dds(s) else readRDS("coding_normalized.rds")
    y <- counts(d)
    ids <- rownames(d)
    nf <- normalizationFactors(d)
    stopifnot(!anyDuplicated(ids),identical(colnames(y),s$run),all(rowSums(y)>0),
              identical(model.matrix(design(d),as.data.frame(colData(d))),x),
              identical(dim(nf),dim(y)),all(is.finite(nf)),all(nf>0),
              !("weights" %in% assayNames(d)),length(resultsNames(d))==0)
    if (!test) {
        audit <- read.delim("gene_filter.tsv")
        stopifnot(length(ids)==17845,identical(ids,audit$gene_id[audit$decision=="retained"]),
                  "avgTxLength" %in% assayNames(d))
    }
    dir.create("fit")
    d <- DESeq(d,test="Wald",fitType="parametric",betaPrior=FALSE,
               minReplicatesForReplace=Inf,parallel=FALSE)
    bad <- function(d) which(!(mcols(d)$betaConv %in% TRUE))
    retry <- length(bad(d))
    if (retry) d <- nbinomWaldTest(d,betaPrior=FALSE,maxit=1000)
    if (length(bad(d))) {
        writeLines(ids[bad(d)],"fit/nonconverged.txt")
        stop("Persistent nonconvergence. Inspect fit/nonconverged.txt before releasing results.")
    }
    print(resultsNames(d))
    stopifnot(identical(resultsNames(d),coef_names),identical(y,counts(d)),
              identical(nf,normalizationFactors(d)),!("replaceCounts" %in% assayNames(d)),
              all(is.na(mcols(d)$maxCooks)),length(mcols(d)$maxCooks)==length(ids))
    # With two samples per design row the native automatic screen has no eligible rows.
    cooks <- assays(d)[["cooks"]]
    cutoff <- qf(.99,5,11)
    stopifnot(identical(dim(cooks),dim(y)),all(is.finite(cooks)))
    high <- apply(cooks,1,max)
    hit <- colnames(y)[max.col(cooks,ties.method="first")]
    write_tab(data.frame(run=s$run,above=colSums(cooks>cutoff),max_cook=apply(cooks,2,max)),
              "fit/influence.tsv")
    inter <- results(d,name=coef_names[5],alpha=.05,independentFiltering=TRUE,
                     pAdjustMethod="BH",cooksCutoff=TRUE)
    early <- results(d,name=coef_names[4],independentFiltering=FALSE,cooksCutoff=TRUE)
    late <- results(d,contrast=unname(weights_de["h24",]),independentFiltering=FALSE,cooksCutoff=TRUE)
    for (res in list(inter,early,late)) {
        stopifnot(identical(rownames(res),ids),all(is.finite(res$log2FoldChange)),
                  all(is.finite(res$lfcSE)),all(res$lfcSE>0),
                  all(is.finite(res$stat)),all(is.finite(res$pvalue)))
    }
    stopifnot(max(abs(late$log2FoldChange-early$log2FoldChange-inter$log2FoldChange))<1e-5)
    if (test) {
        stopifnot(max(abs(inter$log2FoldChange[1:3]-c(2,0,1)))<.02,
                  max(abs(late$log2FoldChange[1:3]-c(2,1,-1)))<.02)
    }
    threshold <- unname(metadata(inter)$filterThreshold)
    use <- inter$baseMean>=threshold
    stopifnot(length(threshold)==1,all(use==!is.na(inter$padj)),
              max(abs(inter$padj[use]-p.adjust(inter$pvalue[use],"BH")))<1e-9)
    adj <- pooled(early$pvalue,late$pvalue)
    zero <- zero_flags(y,s)
    ok4 <- !(zero$zero_4_vehicle & zero$zero_4_drug)
    ok24 <- !(zero$zero_24_vehicle & zero$zero_24_drug)
    tables <- list(interaction=effect_table(inter,inter$padj,ok4 & ok24),
                   h4=effect_table(early,adj[,1],ok4),h24=effect_table(late,adj[,2],ok24))
    for (key in names(tables)) {
        write_tab(data.frame(gene_id=ids,tables[[key]]),paste0("fit/",key,".tsv"))
    }
    diagnostics <- data.frame(gene_id=ids,baseMean=inter$baseMean,disp_gene=mcols(d)$dispGeneEst,
        disp_fit=mcols(d)$dispFit,disp_final=dispersions(d),converged=mcols(d)$betaConv,
        max_cook=high,cook_run=hit,cook_flag=high>cutoff,zero)
    write_tab(diagnostics,"fit/diagnostics.tsv")
    write_tab(data.frame(gene_id=ids,counts(d,normalized=TRUE),check.names=FALSE),"fit/normalized.tsv")
    write_tab(data.frame(coefficient=coef_names,t(weights_de)),"fit/contrasts.tsv")
    write_tab(data.frame(run=rownames(x),x,check.names=FALSE),"fit/design.tsv")
    trend <- attr(dispersionFunction(d),"fitType")
    stopifnot(trend %in% c("parametric","local"))
    summary <- data.frame(genes=length(ids),trend=trend,retried=retry,
        filter_threshold=threshold,primary_tested=sum(use),primary_filtered=sum(!use),
        primary_discoveries=sum(inter$padj<=.05,na.rm=TRUE),secondary_family=length(adj),
        h4_discoveries=sum(adj[,1]<=.05),h24_discoveries=sum(adj[,2]<=.05),
        cook_cutoff=cutoff,cook_flags=sum(high>cutoff),zero_time=sum(!ok4 | !ok24))
    write_tab(summary,"fit/summary.tsv")
    write_tab(metadata(inter)$filterNumRej,"fit/filter_curve.tsv")
    saveRDS(d,"fit/model.rds")
    input <- list(Y=y,x=x,offset=log(nf),param=as.numeric(dispersions(d)),
                  mle=log(2)*cbind(inter$log2FoldChange,inter$lfcSE))
    saveRDS(input,"fit/ape_input.rds")
    writeLines(capture.output(sessionInfo()),"fit/session.txt")
    print(summary)
    cat("PASS: lane-adjusted Wald contrasts and separate BH families\n")
}

shrink_stage <- function(test) {
    suppressPackageStartupMessages(library(apeglm))
    stopifnot(as.character(packageVersion("apeglm"))=="1.32.0")
    a <- readRDS("fit/ape_input.rds")
    stopifnot(nrow(a$Y)==(if(test) 1200 else 17845),ncol(a$x)==5,
              identical(colnames(a$Y),rownames(a$x)),all(is.finite(a$mle)))
    fit <- apeglm::apeglm(Y=a$Y,x=a$x,log.lik=NULL,param=a$param,coef=5,
                          mle=a$mle,offset=a$offset,weights=matrix(1,nrow(a$Y),ncol(a$Y)),
                          method="nbinomCR")
    b <- fit$map[,5]/log(2)
    sd <- fit$sd[,5]/log(2)
    conv <- fit$diag[,"conv"]
    ok <- is.finite(b) & is.finite(sd) & sd>0 & !is.na(conv) & conv==0
    stopifnot(length(ok)==nrow(a$Y),any(ok))
    if (test) stopifnot(ok[1],b[1]>0)
    dir.create("display")
    write_tab(data.frame(gene_id=rownames(a$Y),apeglm_log2FC=b,posterior_sd=sd,
                         convergence=conv,usable=ok),"display/interaction.tsv")
    writeLines(capture.output(dput(fit$prior.control)),"display/prior.txt")
    writeLines(capture.output(sessionInfo()),"display/session.txt")
    cat("PASS: apeglm interaction estimates for display only. Unusable:",sum(!ok),"\n")
}

if (sys.nframe()==0L) {
    args <- commandArgs(trailingOnly=TRUE)
    stopifnot(length(args)==2,args[1] %in% c("fit","shrink"),args[2] %in% c("fixture","study"))
    if (args[1]=="fit") fit_stage(args[2]=="fixture") else shrink_stage(args[2]=="fixture")
}
