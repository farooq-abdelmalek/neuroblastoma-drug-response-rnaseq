# Phase 8. Separate R environments exchange plain lists and matrices.
options(stringsAsFactors=FALSE, contrasts=c("contr.treatment","contr.poly"), digits=15)
write_tsv <- function(x, path) {
    write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
}

study_samples <- function(path) {
    x <- read.delim(path, check.names=FALSE)
    stopifnot(nrow(x)==16L, !anyNA(x), !anyDuplicated(x$run), !anyDuplicated(x$gsm),
              identical(x$run, paste0("SRR",6127388:6127403)), all(x$inferred=="U"),
              sum(x$reads)==340194313, sum(x$mapped)==316130867)
    rownames(x) <- x$run
    x$lane <- factor(x$lane, levels=c("1","2"))
    x$time <- factor(x$hours, levels=c("4","24"))
    x$drug <- factor(x$drug, levels=c("DMSO","HCI2509"))
    stopifnot(!anyNA(x), all(table(x$lane,x$time,x$drug)==2L))
    model <- model.matrix(~lane + time * drug, x)
    stopifnot(qr(model)$rank==5L, identical(colnames(model),
      c("(Intercept)", "lane2", "time24", "drugHCI2509", "time24:drugHCI2509")))
    x
}

gene_info <- function(map) {
    stopifnot(!anyNA(map), !anyDuplicated(map$transcript_id), all(nzchar(map$transcript_id)),
              all(nzchar(map$gene_id)), all(nzchar(map$gene_type)), all(map$length > 0))
    g <- unique(map[c("gene_id","gene_type")])
    stopifnot(!anyDuplicated(g$gene_id))
    rownames(g) <- g$gene_id
    g
}

check_txi <- function(txi, genes, runs) {
    stopifnot(identical(txi$countsFromAbundance,"no"), !anyDuplicated(genes),
              setequal(rownames(txi$counts),genes))
    for (key in c("counts","length","abundance")) {
        a <- txi[[key]]
        stopifnot(is.matrix(a), identical(colnames(a),runs),
                  identical(rownames(a),rownames(txi$counts)), !anyDuplicated(rownames(a)),
                  all(is.finite(a)), all(a>=0))
    }
    stopifnot(all(txi$length>0), all(abs(colSums(txi$abundance)-1e6)<1))
}

aggregate_files <- function(files, map) {
    info <- gene_info(map)
    read_salmon <- function(path) {
        d <- read.delim(path, colClasses=c("character", rep("numeric",4)), quote="", comment.char="")
        stopifnot(identical(names(d), c("Name","Length","EffectiveLength","TPM","NumReads")),
                  nrow(d)==nrow(map), !anyDuplicated(d$Name), !anyNA(d))
        # Standardize order by exact versioned ID, including any PAR suffix.
        idx <- match(map$transcript_id, d$Name)
        stopifnot(!anyNA(idx), all(d$Length[idx]==map$length), all(d$EffectiveLength>0))
        d[idx, , drop=FALSE]
    }
    txi <- tximport::tximport(files, type="salmon", tx2gene=map[c("transcript_id","gene_id")],
        countsFromAbundance="no", ignoreTxVersion=FALSE, ignoreAfterBar=FALSE,
        importer=read_salmon, dropInfReps=TRUE)
    check_txi(txi, info$gene_id, names(files))
    list(txi=txi, genes=info[rownames(txi$counts), , drop=FALSE])
}

fixture_import <- function() {
    folder <- tempfile()
    dir.create(folder)
    map <- data.frame(transcript_id=c("T1.2","T2.1","T3.1_PAR_Y"), gene_id=c("G1.1","G1.1","G2.1_PAR_Y"),
                      gene_type=c("protein_coding","protein_coding","lncRNA"), length=c(200,300,400))
    files <- c(a=file.path(folder,"one.sf"), b=file.path(folder,"two.sf"))
    d <- data.frame(Name=map$transcript_id, Length=map$length, EffectiveLength=c(51,151,251),
                    TPM=c(250000,750000,0), NumReads=c(1.25,8.5,0))
    write_tsv(d, files[1])
    write_tsv(d[3:1,], files[2])
    a <- aggregate_files(files,map)$txi
    stopifnot(all(a$counts["G1.1",]==9.75), all(a$length["G1.1",]==126),
              all(a$counts["G2.1_PAR_Y",]==0))
    cat("PASS: synthetic isoforms, lengths, reordered rows and zero-count gene\n")
}

import_study <- function() {
    suppressPackageStartupMessages(library(tximport))
    stopifnot(as.character(packageVersion("tximport"))=="1.38.2")
    fixture_import()
    samples <- study_samples("primary_qc.tsv")
    map <- read.delim("/tx2gene.tsv", colClasses=c(rep("character",4),"integer"), quote="")
    stopifnot(nrow(map)==646577L)
    files <- setNames(file.path("/quant",samples$run,"out","quant.sf"),samples$run)
    a <- aggregate_files(files,map)
    stopifnot(nrow(a$genes)==78941L, sum(a$genes$gene_type=="protein_coding")==20131L)
    sums <- colSums(a$txi$counts)
    stopifnot(all(abs(sums-samples$mapped)<1))
    dir.create("imported")
    write_tsv(data.frame(run=samples$run, estimated=sums, mapped=samples$mapped,
              genes_positive=colSums(a$txi$counts>0)), "imported/import.tsv")
    a$samples <- samples
    saveRDS(a,"imported/genes.rds",compress=FALSE)
    writeLines(capture.output(sessionInfo()),"imported/session.txt")
    cat("PASS: 646,577 transcripts to 78,941 genes, all 16 sample totals reconciled\n")
}

pca_summary <- function(z, n) {
    v <- apply(z, 1, var)
    keep <- head(order(-v, rownames(z), method="radix"), n)
    pc <- prcomp(t(z[keep,,drop=FALSE]), center=TRUE, scale.=FALSE)
    scores <- pc$x[,1:5,drop=FALSE]
    stopifnot(all(is.finite(scores)), sum(pc$sdev^2)>0)
    list(scores=data.frame(run=rownames(scores),scores),
         pct=100*pc$sdev^2/sum(pc$sdev^2), genes=rownames(z)[keep])
}

sample_qc <- function() {
    suppressPackageStartupMessages(library(DESeq2))
    stopifnot(as.character(packageVersion("DESeq2"))=="1.50.2")
    a <- readRDS("imported/genes.rds")
    s <- a$samples
    stopifnot(identical(s,study_samples("primary_qc.tsv")), identical(rownames(a$genes),rownames(a$txi$counts)))
    check_txi(a$txi, a$genes$gene_id, rownames(s))
    d <- DESeqDataSetFromTximport(a$txi, colData=s, design=~lane + time * drug)
    stopifnot(identical(colnames(d),s$run), identical(rownames(d),a$genes$gene_id),
              all(counts(d)==round(a$txi$counts)), "avgTxLength" %in% assayNames(d))
    coding <- a$genes$gene_type=="protein_coding"
    keep <- coding & rowSums(counts(d))>0
    stopifnot(sum(coding)==20131, sum(keep)>500)
    dir.create("qc")
    a$genes$decision <- ifelse(!coding,"noncoding",ifelse(keep,"retained","zero_after_rounding"))
    write_tsv(a$genes,"qc/gene_filter.tsv")
    d <- estimateSizeFactors(d[keep,], type="ratio")
    nf <- normalizationFactors(d)
    lengths <- assays(d)[["avgTxLength"]]
    rel <- lengths / exp(rowMeans(log(lengths)))
    scalars <- apply(nf/rel,2,median)
    stopifnot(identical(dim(nf),dim(d)), all(is.finite(nf)), all(nf>0),
              max(abs(log(sweep(nf/rel,2,scalars,"/"))))<1e-6)
    saveRDS(d,"qc/coding_normalized.rds")
    # Blind mean-dispersion fit is for transformation only. Keep the saved dataset unfitted.
    transformed <- varianceStabilizingTransformation(d, blind=TRUE, fitType="parametric")
    z <- assay(transformed)
    stopifnot(identical(colnames(z),s$run), all(is.finite(z)))
    saveRDS(z,"qc/blind_vst.rds")
    pc <- pca_summary(z,500)
    full <- pca_summary(z,nrow(z))
    writeLines(pc$genes,"qc/variable_genes.txt")
    write_tsv(pc$scores,"qc/pca500.tsv")
    write_tsv(full$scores,"qc/pca_all.tsv")
    write_tsv(data.frame(component=seq_along(pc$pct),top500_pct=pc$pct,all_pct=full$pct),"qc/variance.tsv")
    write_tsv(data.frame(run=s$run,cor(z),check.names=FALSE),"qc/correlation.tsv")
    write_tsv(data.frame(run=s$run,as.matrix(dist(t(z))),check.names=FALSE),"qc/distance.tsv")
    total <- colSums(counts(d))
    top <- apply(counts(d),2,function(v) sum(head(sort(v,decreasing=TRUE),100)))
    norm <- counts(d,normalized=TRUE)
    write_tsv(data.frame(run=s$run,coding_retained=nrow(z),coding_zero=sum(coding & !keep),
        coding_positive=colSums(counts(d)>0),coding_ge10=colSums(counts(d)>=10),
        coding_count=total,top100_coding_pct=100*top/total,library_factor=scalars,
        norm_median=apply(norm,2,median),norm_q90=apply(norm,2,quantile,probs=0.9)),
        "qc/samples.tsv")
    writeLines(capture.output(sessionInfo()),"qc/session.txt")
    cat("PASS:",nrow(z),"coding genes for sample QC. PC1/2 variance (%)",round(pc$pct[1:2],2),"\n")
}

if (sys.nframe()==0L) {
    mode <- commandArgs(trailingOnly=TRUE)
    stopifnot(length(mode)==1L, mode %in% c("import","qc"))
    if (mode=="import") import_study() else sample_qc()
}
