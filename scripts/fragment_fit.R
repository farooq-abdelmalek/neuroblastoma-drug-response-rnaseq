# Refit the fixed Phase 9 gene set after each new transcript aggregation.
source("gene_qc.R")
source("differential.R")

fit_fragments <- function(mean_bp) {
    suppressPackageStartupMessages(library(DESeq2))
    stopifnot(as.character(packageVersion("DESeq2"))=="1.50.2",mean_bp %in% c(140L,190L))
    s <- study_samples("primary_qc.tsv")
    x <- audit_design(s)
    a <- readRDS("imported/genes.rds")
    stopifnot(identical(s,a$samples))
    check_txi(a$txi,a$genes$gene_id,s$run)
    g <- read.delim("gene_filter.tsv")
    ids <- g$gene_id[g$decision=="retained"]
    stopifnot(length(ids)==17845L,identical(g$gene_id,a$genes$gene_id),
              identical(g$gene_type,a$genes$gene_type),identical(g$gene_id,rownames(a$txi$counts)))
    obj <- DESeqDataSetFromTximport(a$txi,colData=s,design=~lane+time*drug)
    stopifnot(identical(colnames(obj),s$run),identical(rownames(obj),g$gene_id),
              all(counts(obj)==round(a$txi$counts)),identical(model.matrix(design(obj),as.data.frame(colData(obj))),x))
    extra <- g$decision=="zero_after_rounding" & rowSums(counts(obj))>0
    stopifnot(dir.create("fit"))
    put <- function(df,key) write_tab(df,file.path("fit",paste0(key,".tsv")))
    put(data.frame(gene_id=g$gene_id[extra],total=rowSums(counts(obj))[extra]),"outside")
    obj <- obj[ids,]
    y <- counts(obj)
    stopifnot(identical(rownames(y),ids))
    put(data.frame(gene_id=ids,y,check.names=FALSE),"counts")
    keep <- rowSums(y)>0
    d <- obj[keep,]
    lens <- assays(d)[["avgTxLength"]]
    stopifnot(identical(dimnames(lens),dimnames(d)),all(is.finite(lens)),all(lens>0),
              is.null(normalizationFactors(d)),is.null(sizeFactors(d)))
    d <- estimateSizeFactors(d,type="ratio")
    nf <- normalizationFactors(d)
    rel <- lens/exp(rowMeans(log(lens)))
    scalars <- apply(nf/rel,2,median)
    stopifnot(identical(dim(nf),dim(d)),all(is.finite(nf)),all(nf>0),
              max(abs(log(sweep(nf/rel,2,scalars,"/"))))<1e-6,max(abs(rowMeans(log(nf))))<1e-6)
    put(data.frame(run=s$run,scale=scalars),"normalization")
    d <- DESeq(d,test="Wald",fitType="parametric",betaPrior=FALSE,
               minReplicatesForReplace=Inf,parallel=FALSE)
    retry <- sum(!mcols(d)$betaConv %in% TRUE)
    if (retry) d <- nbinomWaldTest(d,betaPrior=FALSE,maxit=1000)
    conv <- mcols(d)$betaConv %in% TRUE
    stopifnot(any(conv),identical(resultsNames(d),coef_names),identical(normalizationFactors(d),nf),
              identical(counts(d),y[keep,,drop=FALSE]),!("replaceCounts" %in% assayNames(d)),
              all(is.na(mcols(d)$maxCooks)),all(is.finite(dispersions(d))),all(dispersions(d)>0))
    fit <- d[conv,]
    idx <- which(keep)[conv]
    a <- results(fit,name=coef_names[5],alpha=.05,independentFiltering=TRUE,
                 pAdjustMethod="BH",cooksCutoff=TRUE)
    b <- results(fit,name=coef_names[4],independentFiltering=FALSE,cooksCutoff=TRUE)
    late <- results(fit,contrast=unname(weights_de["h24",]),independentFiltering=FALSE,cooksCutoff=TRUE)
    for (r in list(a,b,late)) {
        stopifnot(identical(rownames(r),ids[idx]),all(is.finite(r$pvalue)),
                  all(is.finite(r$log2FoldChange)),all(is.finite(r$lfcSE)),all(r$lfcSE>0))
    }
    secondary <- matrix(p.adjust(c(b$pvalue,late$pvalue),"BH",n=2*length(ids)),ncol=2)
    zero <- zero_flags(y,s)
    early_ok <- !(zero$zero_4_vehicle & zero$zero_4_drug)
    late_ok <- !(zero$zero_24_vehicle & zero$zero_24_drug)
    tabs <- list(interaction=effect_table(a,a$padj,(early_ok & late_ok)[idx]),
                 h4=effect_table(b,secondary[,1],early_ok[idx]),
                 h24=effect_table(late,secondary[,2],late_ok[idx]))
    for (k in names(tabs)) {
        tab <- tabs[[k]][match(seq_along(ids),idx),,drop=FALSE]
        tab$status[!keep] <- "all_zero"
        tab$status[which(keep)[!conv]] <- "nonconverged"
        put(data.frame(gene_id=ids,tab),k)
    }
    means <- numeric(length(ids))
    means[keep] <- rowMeans(counts(d,normalized=TRUE))
    put(data.frame(gene_id=ids,baseMean=means,zero),"zeros")
    put(data.frame(mean_bp=mean_bp,n=nrow(x),rank=qr(x)$rank,residual_df=nrow(x)-ncol(x),
                   trend=attr(dispersionFunction(d),"fitType"),retried=retry,failed=sum(!conv),
                   all_zero=sum(!keep),outside=sum(extra),filter_threshold=unname(metadata(a)$filterThreshold),
                   adjusted=sum(!is.na(a$padj)),discoveries=sum(a$padj<=.05,na.rm=TRUE)),"summary")
    writeLines(capture.output(sessionInfo()),"fit/session.txt")
    cat("PASS:",mean_bp,"bp,",length(ids),"original genes,",length(idx),"converged\n")
}

if (sys.nframe()==0L) {
    args <- commandArgs(trailingOnly=TRUE)
    stopifnot(length(args)==1L)
    fit_fragments(as.integer(args[1]))
}
