# Offline tests use base R. Package-specific fixtures run inside the pinned images.
source("scripts/gene_qc.R")
bad <- function(expr) stopifnot(inherits(try(force(expr),silent=TRUE),"try-error"))
samples <- study_samples("metadata/quantification/primary_qc.tsv")
m <- data.frame(transcript_id=c("X.1","X.2"), gene_id=c("A","A"),
                gene_type=c("protein_coding","protein_coding"), length=c(100,300))
stopifnot(nrow(gene_info(m))==1L)
bad(gene_info(rbind(m,m[1,])))
m$gene_type[2] <- "lncRNA"
bad(gene_info(m))
set.seed(104526)
z <- matrix(rnorm(16000),1000,16,dimnames=list(paste0("g",1:1000),samples$run))
p <- pca_summary(z,500)
stopifnot(length(p$genes)==500, identical(p$scores$run,samples$run), abs(sum(p$pct)-100)<1e-8)
x <- list(countsFromAbundance="no", counts=abs(z), abundance=abs(z), length=abs(z)+50)
x$abundance <- 1e6*sweep(x$abundance,2,colSums(x$abundance),"/")
check_txi(x,rownames(z),samples$run)
bad(check_txi(x,rownames(z),rev(samples$run)))
x$length[1,1] <- 0
bad(check_txi(x,rownames(z),samples$run))
cat("PASS: sample ordering, map conflicts, design, PCA and length checks\n")

fixture_deseq <- function() {
    set.seed(104526)
    mu <- exp(runif(nrow(z),log(10),log(2000)))
    a <- matrix(rnbinom(length(z),mu=mu,size=1/(0.08+3/mu)), nrow(z),dimnames=dimnames(z))
    tx <- list(counts=a+0.2, abundance=a, length=1000+abs(z)*100, countsFromAbundance="no")
    d <- DESeqDataSetFromTximport(tx, samples, ~lane + time * drug)
    d <- estimateSizeFactors(d,type="ratio")
    stopifnot(all(counts(d)==a),all(normalizationFactors(d)>0),"avgTxLength" %in% assayNames(d))
    v <- assay(varianceStabilizingTransformation(d,blind=TRUE))
    stopifnot(all(is.finite(v)),identical(colnames(v),samples$run))
    cat("PASS: synthetic DESeq2 length normalization and blind VST\n")
}
