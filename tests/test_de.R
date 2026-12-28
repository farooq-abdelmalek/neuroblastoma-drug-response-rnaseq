# Base R checks without study counts or Bioconductor dependencies.
source("scripts/gene_qc.R")
source("scripts/differential.R")
s <- study_samples("metadata/quantification/primary_qc.tsv")
x <- audit_design(s)
stopifnot(qr(x)$rank==5,all(apply(x,1,function(row) sum(row!=0)>0)))
wrong <- s
wrong$drug <- relevel(wrong$drug,"HCI2509")
stopifnot(inherits(try(audit_design(wrong),silent=TRUE),"try-error"))
toy <- cbind(c(0,0,0,0),c(0,0,0,0),c(0,0,0,0),c(1,0,-2,-1),c(0,2,1,2))
observed <- toy %*% t(weights_de)
stopifnot(all(observed[,"h24"]==c(1,2,-1,1)),all(observed[,"h24"]-observed[,"h4"]==observed[,1]))
adj <- pooled(c(.01,.3,NA),c(.02,.07,.5))
stopifnot(isTRUE(all.equal(as.vector(adj),c(.06,.45,NA,.06,.14,.60))))
z <- matrix(1L,3,16)
z[1,s$time==4] <- 0L
z[2,s$drug=="DMSO" & s$time==24] <- 0L
f <- zero_flags(z,s)
stopifnot(identical(rowSums(f),c(2,1,0)),f$zero_24_vehicle[2],!f$zero_24_drug[2])
r <- list(log2FoldChange=c(0,1,-1),lfcSE=c(.2,.3,.4),stat=c(0,1/.3,-1/.4),pvalue=c(1,.01,.02))
a <- effect_table(r,c(NA,.05,.06),c(FALSE,TRUE,TRUE))
stopifnot(identical(a$discovery,c(NA,TRUE,FALSE)),a$status[1]=="filtered",
          all(a$lo95<a$log2FC),all(a$hi95>a$log2FC))
cat("PASS: contrast direction, pooled denominator, empty arms, intervals and decisions\n")
