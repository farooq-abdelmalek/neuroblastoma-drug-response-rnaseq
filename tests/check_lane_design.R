# Prospective rank and contrast check only. No expression measurements.
d <- read.delim("metadata/GSE104526_design.tsv", colClasses = "character")
m <- read.delim("metadata/qc/raw_metrics.tsv", colClasses = "character")
stopifnot(nrow(m) == 16L, !anyDuplicated(m$run), identical(sort(m$run), sort(d$run)))
d$lane <- factor(m$first_lane[match(d$run, m$run)], levels = c("1","2"))
d$time <- factor(d$hours, levels = c("4", "24"))
d$drug <- factor(d$drug, levels = c("DMSO", "HCI2509"))
stopifnot(all(table(d$lane, d$time, d$drug) == 2L))
x <- model.matrix(~ lane + time * drug, d)
stopifnot(qr(x)$rank == 5L, nrow(x) - qr(x)$rank == 11L)
stopifnot(all(vapply(seq_len(nrow(x)), function(i) qr(x[-i, ])$rank == 5L, logical(1))))
for (l in levels(d$lane)) {
    pick <- function(t, g) colMeans(x[d$lane == l & d$time == t & d$drug == g, , drop=FALSE])
    early <- pick("4", "HCI2509") - pick("4", "DMSO")
    late <- pick("24", "HCI2509") - pick("24", "DMSO")
    stopifnot(all(early == c(0,0,0,1,0)), all(late == c(0,0,0,1,1)),
              all(late - early == c(0,0,0,0,1)))
}
print(table(d$lane, d$time, d$drug))
print(colnames(x))
cat("PASS: candidate first-header design rank 5/5, residual df 11, full rank after every single omission, contrasts verified in both lanes.\n")
