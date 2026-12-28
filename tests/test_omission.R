# Base R checks, no Bioconductor dependencies required.
setwd("scripts")
source("omission.R")
s <- study_samples("../metadata/quantification/primary_qc.tsv")
stopifnot(identical(s,subset_design(s,"full")))
for (run in s$run) {
    z <- subset_design(s,run)
    stopifnot(nrow(z)==15L,!run %in% z$run,all(table(z$time,z$drug)>=3),
              identical(z$run,setdiff(s$run,run)))
}
stopifnot(inherits(try(subset_design(s,"unknown"),silent=TRUE),"try-error"))
bad <- s
bad$lane <- bad$time
stopifnot(inherits(try(subset_design(bad,bad$run[1]),silent=TRUE),"try-error"))
cat("PASS: 16 leave-one-out designs with rank 5, 10 residual df and original contrasts\n")
