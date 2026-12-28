# Rebuild the model from the original counts and effective lengths in every subset.
source("gene_qc.R")
source("differential.R")

subset_design <- function(s,omit) {
    audit_design(s)
    stopifnot(length(omit)==1L,omit %in% c("full",s$run))
    z <- s[s$run!=omit,,drop=FALSE]
    x <- model.matrix(~lane+time*drug,z)
    stopifnot(identical(rownames(x),z$run),nrow(x)==15L+(omit=="full"),qr(x)$rank==5L,
              min(table(z$lane,z$time,z$drug))>=1,min(table(z$time,z$drug))>=3)
    for (l in 1:2) {
        effect <- function(h) {
            k <- z$lane==l & z$time==h
            colMeans(x[k & z$drug=="HCI2509",,drop=FALSE])-
                colMeans(x[k & z$drug=="DMSO",,drop=FALSE])
        }
        stopifnot(all(effect(4)==weights_de["h4",]),all(effect(24)==weights_de["h24",]),
                  all(effect(24)-effect(4)==weights_de["interaction",]))
    }
    z
}

refit <- function(omit) {
    suppressPackageStartupMessages(library(DESeq2))
    stopifnot(as.character(packageVersion("DESeq2"))=="1.50.2")
    s <- study_samples("primary_qc.tsv")
    toy <- omit=="fixture"
    if (toy) {
        omit <- s$run[1]
        y <- counts(synthetic_dds(s))
        y[1200,] <- 0L
        y[1200,1] <- 10L
        lengths <- matrix(rep(seq(200,350,10),each=nrow(y)),nrow(y),dimnames=dimnames(y))
    } else {
        original <- readRDS("coding_normalized.rds")
        y <- counts(original)
        lengths <- assays(original)[["avgTxLength"]]
        stopifnot(nrow(y)==17845L,all(rowSums(y)>0),length(resultsNames(original))==0,
                  identical(model.matrix(design(original),as.data.frame(colData(original))),audit_design(s)))
    }
    stopifnot(!anyDuplicated(rownames(y)),identical(colnames(y),s$run),
              identical(dimnames(lengths),dimnames(y)),all(is.finite(lengths)),all(lengths>0))
    z <- subset_design(s,omit)
    y <- y[,z$run,drop=FALSE]
    ids <- rownames(y)
    keep <- rowSums(y)>0
    lengths <- lengths[keep,z$run,drop=FALSE]
    d <- DESeqDataSetFromMatrix(y[keep,,drop=FALSE],z,~lane+time*drug)
    assays(d)[["avgTxLength"]] <- lengths
    stopifnot(is.null(normalizationFactors(d)),is.null(sizeFactors(d)))
    d <- estimateSizeFactors(d,type="ratio")
    nf <- normalizationFactors(d)
    rel <- lengths/exp(rowMeans(log(lengths)))
    scalars <- apply(nf/rel,2,median)
    stopifnot(identical(dim(nf),dim(d)),all(is.finite(nf)),all(nf>0),
              max(abs(log(sweep(nf/rel,2,scalars,"/"))))<1e-6,
              max(abs(rowMeans(log(nf))))<1e-6)
    if (omit=="full") {
        stopifnot(all(keep),max(abs(log(nf/normalizationFactors(original))))<1e-7)
    }
    d <- DESeq(d,test="Wald",fitType="parametric",betaPrior=FALSE,
               minReplicatesForReplace=Inf,parallel=FALSE)
    retry <- sum(!mcols(d)$betaConv %in% TRUE)
    if (retry) d <- nbinomWaldTest(d,betaPrior=FALSE,maxit=1000)
    conv <- mcols(d)$betaConv %in% TRUE
    stopifnot(identical(resultsNames(d),coef_names),identical(nf,normalizationFactors(d)),
              identical(counts(d),y[keep,,drop=FALSE]),!("replaceCounts" %in% assayNames(d)),
              all(is.na(mcols(d)$maxCooks)),all(is.finite(dispersions(d))),all(dispersions(d)>0))
    # Do not let a failed fit influence independent filtering. Missing rows remain explicit.
    stopifnot(any(conv))
    fit <- d[conv,]
    a <- results(fit,name=coef_names[5],alpha=.05,independentFiltering=TRUE,
                 pAdjustMethod="BH",cooksCutoff=TRUE)
    b <- results(fit,name=coef_names[4],independentFiltering=FALSE,cooksCutoff=TRUE)
    c24 <- results(fit,contrast=unname(weights_de["h24",]),independentFiltering=FALSE,cooksCutoff=TRUE)
    for (res in list(a,b,c24)) {
        stopifnot(identical(rownames(res),ids[keep][conv]),all(is.finite(res$pvalue)),
                  all(is.finite(res$log2FoldChange)),all(is.finite(res$lfcSE)),all(res$lfcSE>0))
    }
    stopifnot(max(abs(c24$log2FoldChange-b$log2FoldChange-a$log2FoldChange))<1e-5)
    secondary <- matrix(p.adjust(c(b$pvalue,c24$pvalue),"BH",n=2*length(ids)),ncol=2)
    zero <- zero_flags(y,z)
    ok4 <- !(zero$zero_4_vehicle & zero$zero_4_drug)
    ok24 <- !(zero$zero_24_vehicle & zero$zero_24_drug)
    idx <- which(keep)[conv]
    tables <- list(interaction=effect_table(a,a$padj,(ok4 & ok24)[idx]),
                   h4=effect_table(b,secondary[,1],ok4[idx]),
                   h24=effect_table(c24,secondary[,2],ok24[idx]))
    folder <- if(toy) "fixture" else omit
    stopifnot(dir.create(folder))
    write <- function(df,key) write_tab(df,file.path(folder,paste0(key,".tsv")))
    for (key in names(tables)) {
        tab <- tables[[key]][match(seq_along(ids),idx),,drop=FALSE]
        tab$status[!keep] <- "all_zero"
        tab$status[which(keep)[!conv]] <- "nonconverged"
        write(data.frame(gene_id=ids,tab),key)
    }
    means <- rep(0,length(ids))
    means[keep] <- rowMeans(counts(d,normalized=TRUE))
    write(data.frame(gene_id=ids,baseMean=means,zero),"zeros")
    write(data.frame(run=z$run,scale=scalars),"normalization")
    trend <- attr(dispersionFunction(d),"fitType")
    stopifnot(trend %in% c("parametric","local"))
    write(data.frame(omitted=omit,n=nrow(z),rank=5,residual_df=nrow(z)-5,trend=trend,
                     retried=retry,failed=sum(!conv),all_zero=sum(!keep),
                     filter_threshold=unname(metadata(a)$filterThreshold),
                     adjusted=sum(!is.na(a$padj)),discoveries=sum(a$padj<=.05,na.rm=TRUE)),"summary")
    writeLines(capture.output(sessionInfo()),file.path(folder,"session.txt"))
    if (toy) {
        stopifnot(sum(!keep)==1,!keep[1200],all(conv),
                  max(abs(a$log2FoldChange[1:3]-c(2,0,1)))<.35)
    }
    cat("PASS:",folder,"using",nrow(z),"libraries and",length(idx),"converged fits\n")
}

if (sys.nframe()==0L) {
    args <- commandArgs(trailingOnly=TRUE)
    stopifnot(length(args)==1)
    refit(args[1])
}
