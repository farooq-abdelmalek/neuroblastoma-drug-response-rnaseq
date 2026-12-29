# One preregistered interaction ranking, one exploratory pathway family.
options(warn=1, digits=17)
Sys.setlocale("LC_COLLATE", "C")
r <- read.delim("ranking.tsv", colClasses=c("character","numeric"))
m <- read.delim("membership.tsv", colClasses="character")
stats <- setNames(r$stat, r$gene_id)
sets <- split(m$gene_id, m$pathway)
stopifnot(length(stats)==17845L, !anyDuplicated(names(stats)), all(is.finite(stats)),
          identical(order(-stats,names(stats),method="radix"),seq_along(stats)),
          identical(stats,sort(stats,decreasing=TRUE)),
          sum(duplicated(stats[stats!=0]))==768L, !anyDuplicated(m),
          all(m$gene_id %in% names(stats)), length(sets)==1403L,
          all(lengths(sets)>=15L & lengths(sets)<=500L),
          length(sets[["R-HSA-3700989"]])==356L, length(sets[["R-HSA-69481"]])==155L)
message("PASS: ordered ranking, ties, pathway sizes and focal sets")
if (identical(commandArgs(TRUE),"check")) quit(status=0)

stopifnot(as.character(packageVersion("fgsea"))=="1.36.2")
data.table::setDTthreads(1L)
worker <- BiocParallel::SerialParam()
stopifnot(BiocParallel::bpworkers(worker)==1L)
# Test both directions before the real call.
toy <- c(5,3,1,-1,-3,-5)
for (s in list(1:2,5:6)) {
    control <- fgsea::calcGseaStat(toy,s,returnLeadingEdge=TRUE)
    stopifnot(abs(control$res-sign(toy[s[1]]))<1e-10,
              all(control$leadingEdge==if (s[1]==1) s else rev(s)))
}
message("PASS: signed enrichment and leading-edge controls")
set.seed(104526)
result <- as.data.frame(fgsea::fgseaMultilevel(
    pathways=sets,stats=stats,sampleSize=101L,minSize=15L,maxSize=500L,
    eps=0,scoreType="std",gseaParam=1,BPPARAM=worker,nPermSimple=10000L))
stopifnot(nrow(result)==length(sets),setequal(result$pathway,names(sets)),
          all(is.finite(result$pval)),all(is.finite(result$NES)),
          all(result$size==lengths(sets)[result$pathway]),
          isTRUE(all.equal(result$padj,p.adjust(result$pval,method="BH"),tolerance=1e-12)))
result$leadingEdge <- vapply(result$leadingEdge,paste,collapse=",",FUN.VALUE=character(1))
dir.create("fit")
write.table(result[order(result$pathway),],"fit/fgsea.tsv",sep="\t",quote=FALSE,row.names=FALSE)
writeLines(capture.output(sessionInfo()),"fit/session.txt")
message("PASS: ",nrow(result)," pathways, one BH correction")
